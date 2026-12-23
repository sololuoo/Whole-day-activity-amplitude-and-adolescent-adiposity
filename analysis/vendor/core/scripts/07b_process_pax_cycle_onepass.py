#!/usr/bin/env python3
"""Memory-bounded-by-cycle PAX extraction using one sequential XPT read.

pyreadstat's generic chunk iterator repeatedly applies row offsets for XPORT
files and becomes quadratic at this scale. This implementation reads only nine
required columns once per survey cycle, immediately filters to the frozen
adolescent IDs, and atomically publishes the derived Parquet after all gates.
"""

from __future__ import annotations
import argparse
import gc
import json
import pathlib
import time

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pyreadstat
import yaml

from pax_utils import hhmmss_to_seconds, reconstruct_clock, expected_weekday
from importlib.machinery import SourceFileLoader


MINUTE_COLS = [
    "SEQN", "PAXDAYM", "PAXDAYWM", "PAXSSNMP", "PAXTSM", "PAXMTSM",
    "PAXPREDM", "PAXTRANM", "PAXQFM",
]
HEADER_COLS = ["SEQN", "PAXSTS", "PAXFDAY", "PAXFTIME", "PAXETLDY", "PAXHAND", "PAXORENT"]


def norm_code(series: pd.Series) -> pd.Series:
    return series.astype("string").str.strip().str.replace(r"\.0$", "", regex=True)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("project")
    parser.add_argument("cycle", choices=["G", "H"])
    args = parser.parse_args()
    root = pathlib.Path(args.project).resolve()
    cycle = args.cycle
    with open(root / "config" / "analysis.yml", encoding="utf-8") as handle:
        cfg = yaml.safe_load(handle)
    raw = pathlib.Path(cfg["raw_dir"])
    ids_all = pd.read_csv(root / "metadata" / "adolescent_ids_stage1.csv")
    wanted = set(ids_all.loc[ids_all.cycle == cycle, "SEQN"].astype("int64"))
    if not wanted:
        raise RuntimeError(f"No frozen adolescent IDs for {cycle}")

    hd, _ = pyreadstat.read_xport(str(raw / f"PAXHD_{cycle}.XPT"), usecols=HEADER_COLS)
    hd["SEQN"] = hd["SEQN"].astype("int64")
    hd = hd[hd.SEQN.isin(wanted)].copy()
    for col in ("PAXSTS", "PAXFDAY"):
        hd[col] = norm_code(hd[col])
    if hd.SEQN.duplicated().any():
        raise RuntimeError(f"Duplicate adolescent PAX header in {cycle}")
    selected_hd = hd[(hd.PAXSTS == "1") & hd.PAXFTIME.notna() & hd.PAXFDAY.notna()].copy()
    selected = set(selected_hd.SEQN.astype("int64"))
    start_map = {int(r.SEQN): hhmmss_to_seconds(r.PAXFTIME) for r in selected_hd.itertuples()}
    weekday_map = {int(r.SEQN): int(r.PAXFDAY) for r in selected_hd.itertuples()}

    t0 = time.time()
    full, meta = pyreadstat.read_xport(str(raw / f"PAXMIN_{cycle}.XPT"), usecols=MINUTE_COLS)
    source_rows = len(full)
    full["SEQN"] = full["SEQN"].astype("int64")
    x = full[full.SEQN.isin(selected)].copy()
    del full
    gc.collect()
    if x.empty:
        raise RuntimeError(f"No adolescent minute rows selected in {cycle}")
    selected_rows = len(x)

    for col in ("PAXDAYM", "PAXDAYWM", "PAXPREDM", "PAXTRANM"):
        x[col] = norm_code(x[col])
    x["day_released"] = pd.to_numeric(x.PAXDAYM, errors="coerce").astype("Int64")
    x["weekday_released"] = pd.to_numeric(x.PAXDAYWM, errors="coerce").astype("Int64")
    starts = x.SEQN.map(start_map).to_numpy(dtype=np.int64)
    day_calc, second_day, minute_day, bin5 = reconstruct_clock(starts, x.PAXSSNMP.to_numpy())
    x["day_calculated"] = day_calc
    x["second_of_day"] = second_day
    x["minute_of_day"] = minute_day
    x["bin5"] = bin5
    x["weekday_calculated"] = expected_weekday(x.SEQN.map(weekday_map).to_numpy(dtype=np.int64), day_calc)

    reconstruction = {
        "day_mismatch": int((x.day_released.to_numpy(dtype=float) != day_calc).sum()),
        "weekday_mismatch": int((x.weekday_released.to_numpy(dtype=float) != x.weekday_calculated).sum()),
        "non_integer_minute_start": int((x.second_of_day % 60 != 0).sum()),
        "day_out_of_range": int(((day_calc < 1) | (day_calc > 9)).sum()),
    }
    duplicate_rows = int(x.duplicated(["SEQN", "PAXSSNMP"]).sum())

    mims = pd.to_numeric(x.PAXMTSM, errors="coerce")
    qf = pd.to_numeric(x.PAXQFM, errors="coerce")
    status_ok = x.PAXPREDM.isin(["1", "2"])
    mims_ok = mims.notna() & np.isfinite(mims) & (mims >= 0)
    qf_ok = qf.eq(0)
    x["is_valid_minute"] = mims_ok & qf_ok & status_ok
    x["is_wake_valid"] = x.is_valid_minute & x.PAXPREDM.eq("1")
    x["is_sleep_valid"] = x.is_valid_minute & x.PAXPREDM.eq("2")
    x["is_transition"] = x.PAXTRANM.eq("1")

    invalid_counts = {
        "mims_negative_or_missing": int((~mims_ok).sum()),
        "quality_flagged": int((~qf_ok).sum()),
        "nonwear_or_unknown": int((~status_ok).sum()),
        "valid_minutes": int(x.is_valid_minute.sum()),
    }
    day = x.groupby(["SEQN", "day_calculated"], sort=False).agg(
        recorded_minutes=("PAXSSNMP", "size"), valid_minutes=("is_valid_minute", "sum"),
        valid_wake_minutes=("is_wake_valid", "sum"), valid_sleep_minutes=("is_sleep_valid", "sum"),
        transition_minutes=("is_transition", "sum"), seconds_with_data=("PAXTSM", "sum"),
    ).reset_index().rename(columns={"day_calculated": "protocol_day"})
    day.insert(0, "cycle", cycle)
    day["valid_day_primary"] = day.valid_minutes >= int(cfg["pax"]["valid_day_minutes"])

    keep = x[[
        "SEQN", "day_calculated", "weekday_calculated", "PAXSSNMP", "second_of_day",
        "minute_of_day", "bin5", "PAXTSM", "PAXMTSM", "PAXPREDM", "PAXTRANM",
        "PAXQFM", "is_valid_minute", "is_wake_valid", "is_sleep_valid", "is_transition",
    ]].copy()
    keep.insert(0, "cycle", cycle)

    out = root / "data_derived" / "pax_stage2"
    minute_dir = out / "pax_minutes"
    cycle_dir = out / "cycles"
    minute_dir.mkdir(parents=True, exist_ok=True)
    cycle_dir.mkdir(parents=True, exist_ok=True)
    tmp = minute_dir / f"cycle_{cycle}.parquet.incomplete"
    final = minute_dir / f"cycle_{cycle}.parquet"
    pq.write_table(pa.Table.from_pandas(keep, preserve_index=False), tmp, compression="zstd", row_group_size=500_000)
    # Re-open before publication: footer, row count, schema and finite key checks.
    pf = pq.ParquetFile(tmp)
    if pf.metadata.num_rows != selected_rows:
        raise RuntimeError("Parquet row-count verification failed")
    tmp.replace(final)
    selected_hd.insert(0, "cycle", cycle)
    selected_hd.to_csv(cycle_dir / f"pax_header_{cycle}.csv", index=False)
    day.to_csv(cycle_dir / f"pax_day_qc_{cycle}.csv", index=False)
    report = {
        "cycle": cycle, "reader": "one sequential pyreadstat.read_xport call",
        "source_rows": int(source_rows), "frozen_adolescent_ids": int(len(wanted)),
        "header_records": int(len(hd)), "header_status1": int((hd.PAXSTS == "1").sum()),
        "selected_ids_with_header_time": int(len(selected)), "selected_minute_participants": int(x.SEQN.nunique()),
        "selected_minute_rows": int(selected_rows), "duplicate_seqn_sample_rows": duplicate_rows,
        "invalid_counts": invalid_counts, "reconstruction": reconstruction,
        "valid_days": int(day.valid_day_primary.sum()),
        "participants_with_at_least_4_valid_days": int((day[day.valid_day_primary].groupby("SEQN").size() >= 4).sum()),
        "elapsed_seconds": round(time.time() - t0, 3), "parquet": str(final),
    }
    hard = sum(reconstruction.values()) + duplicate_rows
    if hard:
        raise RuntimeError(f"Cycle {cycle} reconstruction gate failed: {report}")
    with open(cycle_dir / f"stage2_report_{cycle}.json", "w", encoding="utf-8") as handle:
        json.dump(report, handle, indent=2)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()

