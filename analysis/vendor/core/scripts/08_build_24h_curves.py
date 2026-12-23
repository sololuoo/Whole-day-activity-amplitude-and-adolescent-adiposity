#!/usr/bin/env python3
"""Stage 3: aggregate valid PAX minutes to day bins and person 24-h curves."""

from __future__ import annotations
import argparse
import json
import pathlib
import hashlib

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import pyarrow as pa
import yaml

from pax_utils import circular_interpolate


def atomic_write_parquet(df: pd.DataFrame, path: pathlib.Path) -> None:
    """Publish a parquet file only after it can be reopened with the expected rows."""
    tmp = path.with_suffix(path.suffix + ".incomplete")
    pq.write_table(pa.Table.from_pandas(df, preserve_index=False), tmp, compression="zstd")
    if pq.ParquetFile(tmp).metadata.num_rows != len(df):
        raise RuntimeError(f"Parquet verification failed: {path}")
    tmp.replace(path)


def sha256(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("project")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    root = pathlib.Path(args.project).resolve()
    with open(root / "config" / "analysis.yml", encoding="utf-8") as handle:
        cfg = yaml.safe_load(handle)
    p = cfg["pax"]
    source_tag = "pax_dryrun" if args.dry_run else "pax_stage2"
    output_tag = "curve_dryrun" if args.dry_run else "curve_stage3"
    source = root / "data_derived" / source_tag
    output = root / "data_derived" / output_tag
    output.mkdir(parents=True, exist_ok=True)
    day_qc = pd.read_csv(source / "pax_day_qc.csv")
    valid_days = day_qc[day_qc["valid_day_primary"] == True][["cycle", "SEQN", "protocol_day"]].copy()
    valid_days["SEQN"] = valid_days["SEQN"].astype("int64")
    valid_days["protocol_day"] = valid_days["protocol_day"].astype("int64")
    valid_days_join = valid_days.rename(columns={"protocol_day": "day_calculated"})

    daily_parts = []
    for cycle in ("G", "H"):
        path = source / "pax_minutes" / f"cycle_{cycle}.parquet"
        pf = pq.ParquetFile(path)
        for batch in pf.iter_batches(batch_size=1_000_000, columns=[
            "cycle", "SEQN", "day_calculated", "weekday_calculated", "bin5", "PAXMTSM", "is_valid_minute"
        ]):
            x = batch.to_pandas()
            x["SEQN"] = x["SEQN"].astype("int64")
            x["day_calculated"] = x["day_calculated"].astype("int64")
            x = x.merge(valid_days_join, on=["cycle", "SEQN", "day_calculated"], how="inner", validate="many_to_one")
            if x.empty:
                continue
            x["valid_mims"] = np.where(x["is_valid_minute"], x["PAXMTSM"], np.nan)
            g = x.groupby(["cycle", "SEQN", "day_calculated", "weekday_calculated", "bin5"], sort=False).agg(
                valid_minutes_in_bin=("is_valid_minute", "sum"),
                mims_sum=("valid_mims", "sum"),
            ).reset_index()
            daily_parts.append(g)
    if not daily_parts:
        raise RuntimeError("No valid-day 5-minute aggregates were created")
    bins = pd.concat(daily_parts, ignore_index=True).groupby(
        ["cycle", "SEQN", "day_calculated", "weekday_calculated", "bin5"], sort=False
    ).agg(valid_minutes_in_bin=("valid_minutes_in_bin", "sum"), mims_sum=("mims_sum", "sum")).reset_index()
    bins["bin_valid_primary"] = bins["valid_minutes_in_bin"] >= int(p["minimum_valid_minutes_per_bin"])
    bins["mims_5min_mean"] = np.where(
        bins["bin_valid_primary"], bins["mims_sum"] / bins["valid_minutes_in_bin"], np.nan
    )
    valid_day_bin_rows = int(len(bins))
    atomic_write_parquet(bins, output / "pax_5min_valid_days.parquet")

    # Only participants with >=4 valid days enter person-curve construction.
    day_calendar = bins[["cycle", "SEQN", "day_calculated", "weekday_calculated"]].drop_duplicates()
    if day_calendar.duplicated(["cycle", "SEQN", "day_calculated"]).any():
        raise RuntimeError("A protocol day maps to more than one weekday")
    valid_days = valid_days.merge(
        day_calendar.rename(columns={"day_calculated": "protocol_day"}),
        on=["cycle", "SEQN", "protocol_day"], how="left", validate="one_to_one"
    )
    if valid_days["weekday_calculated"].isna().any():
        raise RuntimeError("Valid-day weekday mapping is incomplete")
    valid_days["day_type"] = np.where(valid_days["weekday_calculated"].isin([1, 7]), "weekend", "weekday")
    person_days = valid_days.groupby(["cycle", "SEQN"]).agg(
        valid_days=("protocol_day", "size"),
        valid_weekdays=("day_type", lambda x: int((x == "weekday").sum())),
        valid_weekend_days=("day_type", lambda x: int((x == "weekend").sum())),
    ).reset_index()
    eligible = person_days[person_days.valid_days >= int(p["minimum_valid_days"])].copy()
    eligible["SEQN"] = eligible["SEQN"].astype("int64")
    bins["SEQN"] = bins["SEQN"].astype("int64")
    bins = bins.merge(eligible[["cycle", "SEQN"]], on=["cycle", "SEQN"], how="inner", validate="many_to_one")
    bins["day_type"] = np.where(bins["weekday_calculated"].isin([1, 7]), "weekend", "weekday")
    person_bin = bins[bins["bin_valid_primary"]].groupby(["cycle", "SEQN", "bin5"]).agg(
        contributing_days=("mims_5min_mean", "count"),
        contributing_weekdays=("day_type", lambda x: int((x == "weekday").sum())),
        contributing_weekend_days=("day_type", lambda x: int((x == "weekend").sum())),
        mims_person_mean=("mims_5min_mean", "mean"),
    ).reset_index()
    person_bin.loc[
        person_bin["contributing_days"] < int(p["minimum_contributing_days_per_person_bin"]),
        "mims_person_mean"
    ] = np.nan

    curves, qc = [], []
    for row in eligible.itertuples(index=False):
        sub = person_bin[(person_bin.cycle == row.cycle) & (person_bin.SEQN == row.SEQN)]
        values = np.full(int(p["expected_bins_per_day"]), np.nan)
        contrib = np.zeros(int(p["expected_bins_per_day"]), dtype=int)
        contrib_weekday = np.zeros(int(p["expected_bins_per_day"]), dtype=int)
        contrib_weekend = np.zeros(int(p["expected_bins_per_day"]), dtype=int)
        if len(sub):
            idx = sub.bin5.astype(int).to_numpy()
            values[idx] = sub.mims_person_mean.to_numpy()
            contrib[idx] = sub.contributing_days.astype(int).to_numpy()
            contrib_weekday[idx] = sub.contributing_weekdays.astype(int).to_numpy()
            contrib_weekend[idx] = sub.contributing_weekend_days.astype(int).to_numpy()
        observed = int(np.isfinite(values).sum())
        missing = len(values) - observed
        curve_eligible = observed >= int(p["minimum_observed_person_bins"]) and missing <= int(p["maximum_circularly_interpolated_bins"])
        interpolated = circular_interpolate(values) if curve_eligible else np.full_like(values, np.nan)
        qc.append({"cycle": row.cycle, "SEQN": int(row.SEQN), "valid_days": int(row.valid_days),
                   "valid_weekdays": int(row.valid_weekdays), "valid_weekend_days": int(row.valid_weekend_days),
                   "observed_bins": observed, "missing_bins": missing, "curve_eligible_primary": bool(curve_eligible)})
        if curve_eligible:
            for b in range(len(values)):
                curves.append({"cycle": row.cycle, "SEQN": int(row.SEQN), "bin5": b,
                               "minute_of_day": b * 5, "mims_observed": values[b],
                               "mims_interpolated": interpolated[b], "contributing_days": int(contrib[b]),
                               "contributing_weekdays": int(contrib_weekday[b]),
                               "contributing_weekend_days": int(contrib_weekend[b]),
                               "was_interpolated": bool(not np.isfinite(values[b]))})
    qc_df = pd.DataFrame(qc)
    curve_df = pd.DataFrame(curves)
    qc_df.to_csv(output / "pax_person_curve_qc.csv", index=False)
    atomic_write_parquet(curve_df, output / "pax_person_curve_long.parquet")
    if not curve_df.empty:
        wide = curve_df.pivot(index=["cycle", "SEQN"], columns="bin5", values="mims_interpolated").reset_index()
        wide.columns = [str(c) if isinstance(c, str) else f"bin_{int(c):03d}" for c in wide.columns]
        wide_tmp = output / "pax_person_curve_288.csv.gz.incomplete"
        wide.to_csv(wide_tmp, index=False, compression="gzip")
        pd.read_csv(wide_tmp, nrows=1, compression="gzip")
        wide_tmp.replace(output / "pax_person_curve_288.csv.gz")
    report = {
        "mode": output_tag,
        "participants_with_any_valid_day": int(person_days.shape[0]),
        "participants_with_at_least_4_valid_days": int(eligible.shape[0]),
        "participants_curve_eligible": int(qc_df.curve_eligible_primary.sum()),
        "valid_days": int(len(valid_days)),
        "valid_day_bins_before_person_eligibility_filter": valid_day_bin_rows,
        "valid_day_bins_among_person_eligible": int(len(bins)),
        "daily_bin_rule": ">=4 valid minutes of 5",
        "person_bin_rule": ">=2 valid days",
        "curve_rule": ">=274/288 observed; <=14 circularly interpolated",
        "source_parquet_sha256": {
            c: sha256(source / "pax_minutes" / f"cycle_{c}.parquet") for c in ("G", "H")
        },
    }
    with open(output / "stage3_processing_report.json", "w", encoding="utf-8") as handle:
        json.dump(report, handle, indent=2)
    if curve_df.empty or len(curve_df) != int(qc_df.curve_eligible_primary.sum()) * 288:
        raise RuntimeError("Stage-3 curve dimension gate failed")
    if not np.isfinite(curve_df["mims_interpolated"]).all() or (curve_df["mims_interpolated"] < 0).any():
        raise RuntimeError("Stage-3 finite/nonnegative MIMS gate failed")
    if (curve_df["contributing_days"] != curve_df["contributing_weekdays"] + curve_df["contributing_weekend_days"]).any():
        raise RuntimeError("Stage-3 weekday/weekend contribution reconciliation failed")
    print(f"Stage 3 {'dry-run' if args.dry_run else 'full'} PASS: {report}")


if __name__ == "__main__":
    main()
