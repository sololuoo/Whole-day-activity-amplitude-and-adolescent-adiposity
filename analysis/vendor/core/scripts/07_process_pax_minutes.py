#!/usr/bin/env python3
"""Stage 2: filter adolescent NHANES PAX minutes and produce day-level QC."""

from __future__ import annotations
import argparse
import json
import pathlib
import time
from collections import defaultdict

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pyreadstat
import yaml

from pax_utils import hhmmss_to_seconds, reconstruct_clock, expected_weekday


MINUTE_COLS = [
    "SEQN", "PAXDAYM", "PAXDAYWM", "PAXSSNMP", "PAXTSM", "PAXMTSM",
    "PAXPREDM", "PAXTRANM", "PAXQFM",
]
HEADER_COLS = ["SEQN", "PAXSTS", "PAXFDAY", "PAXFTIME", "PAXETLDY", "PAXHAND", "PAXORENT"]


def norm_code(series: pd.Series) -> pd.Series:
    return series.astype("string").str.strip().str.replace(r"\.0$", "", regex=True)


def load_header(raw_dir: pathlib.Path, cycle: str, ids: set[int]) -> pd.DataFrame:
    hd, _ = pyreadstat.read_xport(str(raw_dir / f"PAXHD_{cycle}.XPT"), usecols=HEADER_COLS)
    hd["SEQN"] = hd["SEQN"].astype("int64")
    hd = hd[hd["SEQN"].isin(ids)].copy()
    for col in ("PAXSTS", "PAXFDAY"):
        hd[col] = norm_code(hd[col])
    if hd["SEQN"].duplicated().any():
        raise RuntimeError(f"Duplicate header SEQN in cycle {cycle}")
    return hd


def select_ids(hd: pd.DataFrame, limit: int | None) -> list[int]:
    eligible = hd.loc[(hd["PAXSTS"] == "1") & hd["PAXFTIME"].notna(), "SEQN"].astype(int).sort_values()
    return eligible.head(limit).tolist() if limit else eligible.tolist()


def process_cycle(root: pathlib.Path, raw_dir: pathlib.Path, cycle: str, all_ids: set[int], limit: int | None, tag: str):
    hd_all = load_header(raw_dir, cycle, all_ids)
    selected = select_ids(hd_all, limit)
    hd = hd_all[hd_all["SEQN"].isin(selected)].copy()
    if not selected:
        raise RuntimeError(f"No PAXSTS=1 adolescent headers in cycle {cycle}")
    start_map = {int(row.SEQN): hhmmss_to_seconds(row.PAXFTIME) for row in hd.itertuples()}
    weekday_map = {int(row.SEQN): int(row.PAXFDAY) for row in hd.itertuples()}

    out_dir = root / "data_derived" / tag / "pax_minutes"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / f"cycle_{cycle}.parquet"
    writer = None
    rows_scanned = rows_selected = duplicate_rows = 0
    invalid_counts = defaultdict(int)
    reconstruction = defaultdict(int)
    last_selected_key: tuple[int, int] | None = None
    day_parts: list[pd.DataFrame] = []
    t0 = time.time()

    reader = pyreadstat.read_file_in_chunks(
        pyreadstat.read_xport,
        str(raw_dir / f"PAXMIN_{cycle}.XPT"),
        chunksize=500_000,
        usecols=MINUTE_COLS,
    )
    max_selected = max(selected)
    for chunk, _meta in reader:
        rows_scanned += len(chunk)
        chunk["SEQN"] = chunk["SEQN"].astype("int64")
        # Released PAXMIN files are ordered by SEQN; in dry-run mode stop after
        # the last selected early ID has been passed. Full mode scans all rows.
        if limit and len(chunk) and chunk["SEQN"].min() > max_selected:
            break
        x = chunk[chunk["SEQN"].isin(selected)].copy()
        if x.empty:
            continue
        rows_selected += len(x)
        for col in ("PAXDAYM", "PAXDAYWM", "PAXPREDM", "PAXTRANM"):
            x[col] = norm_code(x[col])
        x["day_released"] = pd.to_numeric(x["PAXDAYM"], errors="coerce").astype("Int64")
        x["weekday_released"] = pd.to_numeric(x["PAXDAYWM"], errors="coerce").astype("Int64")
        starts = x["SEQN"].map(start_map).to_numpy(dtype=np.int64)
        day_calc, second_day, minute_day, bin5 = reconstruct_clock(starts, x["PAXSSNMP"].to_numpy())
        x["day_calculated"] = day_calc
        x["second_of_day"] = second_day
        x["minute_of_day"] = minute_day
        x["bin5"] = bin5
        first_wd = x["SEQN"].map(weekday_map).to_numpy(dtype=np.int64)
        x["weekday_calculated"] = expected_weekday(first_wd, day_calc)

        reconstruction["day_mismatch"] += int((x["day_released"].to_numpy(dtype=float) != day_calc).sum())
        reconstruction["weekday_mismatch"] += int((x["weekday_released"].to_numpy(dtype=float) != x["weekday_calculated"]).sum())
        reconstruction["non_integer_minute_start"] += int((x["second_of_day"] % 60 != 0).sum())
        reconstruction["day_out_of_range"] += int(((day_calc < 1) | (day_calc > 9)).sum())

        duplicate_rows += int(x.duplicated(["SEQN", "PAXSSNMP"]).sum())
        first_key = (int(x.iloc[0]["SEQN"]), int(x.iloc[0]["PAXSSNMP"]))
        if last_selected_key == first_key:
            duplicate_rows += 1
        last_key_row = x.iloc[-1]
        last_selected_key = (int(last_key_row["SEQN"]), int(last_key_row["PAXSSNMP"]))

        mims = pd.to_numeric(x["PAXMTSM"], errors="coerce")
        qf = pd.to_numeric(x["PAXQFM"], errors="coerce")
        status_ok = x["PAXPREDM"].isin(["1", "2"])
        mims_ok = mims.notna() & np.isfinite(mims) & (mims >= 0)
        qf_ok = qf.eq(0)
        x["is_valid_minute"] = mims_ok & qf_ok & status_ok
        x["is_wake_valid"] = x["is_valid_minute"] & x["PAXPREDM"].eq("1")
        x["is_sleep_valid"] = x["is_valid_minute"] & x["PAXPREDM"].eq("2")
        x["is_transition"] = x["PAXTRANM"].eq("1")
        invalid_counts["mims_negative_or_missing"] += int((~mims_ok).sum())
        invalid_counts["quality_flagged"] += int((~qf_ok).sum())
        invalid_counts["nonwear_or_unknown"] += int((~status_ok).sum())
        invalid_counts["valid_minutes"] += int(x["is_valid_minute"].sum())

        day_parts.append(x.groupby(["SEQN", "day_calculated"], sort=False).agg(
            recorded_minutes=("PAXSSNMP", "size"),
            valid_minutes=("is_valid_minute", "sum"),
            valid_wake_minutes=("is_wake_valid", "sum"),
            valid_sleep_minutes=("is_sleep_valid", "sum"),
            transition_minutes=("is_transition", "sum"),
            seconds_with_data=("PAXTSM", "sum"),
        ).reset_index())

        keep = x[[
            "SEQN", "day_calculated", "weekday_calculated", "PAXSSNMP",
            "second_of_day", "minute_of_day", "bin5", "PAXTSM", "PAXMTSM",
            "PAXPREDM", "PAXTRANM", "PAXQFM", "is_valid_minute",
            "is_wake_valid", "is_sleep_valid", "is_transition",
        ]].copy()
        keep.insert(0, "cycle", cycle)
        table = pa.Table.from_pandas(keep, preserve_index=False)
        if writer is None:
            writer = pq.ParquetWriter(out_path, table.schema, compression="zstd")
        writer.write_table(table)
    if writer is not None:
        writer.close()
    else:
        raise RuntimeError(f"No minute rows selected for cycle {cycle}")

    day_df = pd.concat(day_parts, ignore_index=True).groupby(
        ["SEQN", "day_calculated"], sort=False, as_index=False
    ).agg({
        "recorded_minutes": "sum", "valid_minutes": "sum",
        "valid_wake_minutes": "sum", "valid_sleep_minutes": "sum",
        "transition_minutes": "sum", "seconds_with_data": "sum",
    })
    day_df = day_df.rename(columns={"day_calculated": "protocol_day"})
    day_df.insert(0, "cycle", cycle)
    day_df["valid_day_primary"] = day_df["valid_minutes"] >= 1200
    day_df = day_df.sort_values(["SEQN", "protocol_day"])
    hd.insert(0, "cycle", cycle)
    report = {
        "cycle": cycle,
        "mode": tag,
        "header_adolescents_all": int(len(hd_all)),
        "header_status1_all": int((hd_all["PAXSTS"] == "1").sum()),
        "selected_ids": int(len(selected)),
        "rows_scanned": int(rows_scanned),
        "rows_selected": int(rows_selected),
        "duplicate_seqn_sample_rows": int(duplicate_rows),
        "invalid_counts": dict(invalid_counts),
        "reconstruction": dict(reconstruction),
        "elapsed_seconds": round(time.time() - t0, 3),
        "parquet": str(out_path),
    }
    return hd, day_df, report


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("project")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    root = pathlib.Path(args.project).resolve()
    with open(root / "config" / "analysis.yml", encoding="utf-8") as handle:
        cfg = yaml.safe_load(handle)
    raw_dir = pathlib.Path(cfg["raw_dir"])
    ids = pd.read_csv(root / "metadata" / "adolescent_ids_stage1.csv")
    tag = "pax_dryrun" if args.dry_run else "pax_stage2"
    limit = int(cfg["pax"]["dry_run_per_cycle"]) if args.dry_run else None
    headers, days, reports = [], [], []
    for cycle in ("G", "H"):
        cycle_ids = set(ids.loc[ids["cycle"] == cycle, "SEQN"].astype(int))
        hd, day, report = process_cycle(root, raw_dir, cycle, cycle_ids, limit, tag)
        headers.append(hd); days.append(day); reports.append(report)
    out = root / "data_derived" / tag
    pd.concat(headers, ignore_index=True).to_csv(out / "pax_header_adolescent.csv", index=False)
    pd.concat(days, ignore_index=True).to_csv(out / "pax_day_qc.csv", index=False)
    with open(out / "stage2_processing_report.json", "w", encoding="utf-8") as handle:
        json.dump(reports, handle, indent=2)
    # Hard gates: released and reconstructed day/weekday must match exactly;
    # sample-time keys must be unique and no record may leave days 1-9.
    hard = [sum(r["reconstruction"].values()) + r["duplicate_seqn_sample_rows"] for r in reports]
    if any(hard):
        raise RuntimeError(f"Stage-2 reconstruction gate failed: {hard}")
    print(f"Stage 2 {'dry-run' if args.dry_run else 'full'} PASS")


if __name__ == "__main__":
    main()
