#!/usr/bin/env python3
"""Build one-factor-at-a-time alternative PAX cohorts and 288-point curves."""
from __future__ import annotations
import argparse, hashlib, json
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import yaml

from pax_utils import circular_interpolate


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def atomic_csv_gz(frame: pd.DataFrame, path: Path) -> None:
    tmp = path.with_suffix(path.suffix + ".incomplete")
    frame.to_csv(tmp, index=False, compression="gzip")
    chk = pd.read_csv(tmp, nrows=2, compression="gzip")
    if list(chk.columns) != list(frame.columns):
        raise RuntimeError(f"CSV verification failed: {path}")
    tmp.replace(path)


def aggregate_minutes(root: Path, exclude_transition: bool) -> pd.DataFrame:
    parts = []
    cols = ["cycle", "SEQN", "day_calculated", "weekday_calculated", "bin5",
            "PAXMTSM", "is_valid_minute", "is_transition"]
    for cycle in ("G", "H"):
        pf = pq.ParquetFile(root / "data_derived" / "pax_stage2" / "pax_minutes" / f"cycle_{cycle}.parquet")
        for batch in pf.iter_batches(batch_size=1_000_000, columns=cols):
            x = batch.to_pandas()
            valid = x["is_valid_minute"].fillna(False).astype(bool)
            if exclude_transition:
                valid &= ~x["is_transition"].fillna(False).astype(bool)
            x["valid"] = valid
            x["valid_mims"] = np.where(valid, pd.to_numeric(x["PAXMTSM"], errors="coerce"), 0.0)
            g = x.groupby(["cycle", "SEQN", "day_calculated", "weekday_calculated", "bin5"], sort=False).agg(
                valid_minutes_in_bin=("valid", "sum"), mims_sum=("valid_mims", "sum")
            ).reset_index()
            parts.append(g)
    z = pd.concat(parts, ignore_index=True).groupby(
        ["cycle", "SEQN", "day_calculated", "weekday_calculated", "bin5"], sort=False
    ).agg(valid_minutes_in_bin=("valid_minutes_in_bin", "sum"), mims_sum=("mims_sum", "sum")).reset_index()
    z["SEQN"] = z["SEQN"].astype("int64")
    z["day_calculated"] = z["day_calculated"].astype("int64")
    z["bin5"] = z["bin5"].astype("int64")
    if z.duplicated(["cycle", "SEQN", "day_calculated", "bin5"]).any():
        raise RuntimeError("Daily-bin aggregation did not produce unique keys")
    return z


def build_scenario(bins: pd.DataFrame, name: str, spec: dict, output: Path) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    day = bins.groupby(["cycle", "SEQN", "day_calculated"], sort=False).agg(
        valid_minutes=("valid_minutes_in_bin", "sum"),
        weekday_calculated=("weekday_calculated", "first")
    ).reset_index()
    valid_days = day[day.valid_minutes >= int(spec["valid_day_minutes"])].copy()
    person_days = valid_days.groupby(["cycle", "SEQN"], sort=False).agg(
        valid_days=("day_calculated", "size")
    ).reset_index()
    eligible_days = person_days[person_days.valid_days >= int(spec["minimum_valid_days"])].copy()
    vd = valid_days.merge(eligible_days[["cycle", "SEQN"]], on=["cycle", "SEQN"], how="inner", validate="many_to_one")
    use = bins.merge(vd[["cycle", "SEQN", "day_calculated"]], on=["cycle", "SEQN", "day_calculated"], how="inner", validate="many_to_one")
    use["day_bin_valid"] = use.valid_minutes_in_bin >= 4
    use["day_bin_mean"] = np.where(use.day_bin_valid, use.mims_sum / use.valid_minutes_in_bin.replace(0, np.nan), np.nan)
    pb = use[use.day_bin_valid].groupby(["cycle", "SEQN", "bin5"], sort=False).agg(
        contributing_days=("day_bin_mean", "count"), mims_person_mean=("day_bin_mean", "mean")
    ).reset_index()
    pb.loc[pb.contributing_days < 2, "mims_person_mean"] = np.nan

    curves, qcs = [], []
    for row in eligible_days.itertuples(index=False):
        sub = pb[(pb.cycle == row.cycle) & (pb.SEQN == row.SEQN)]
        y = np.full(288, np.nan)
        if len(sub):
            y[sub.bin5.astype(int).to_numpy()] = sub.mims_person_mean.to_numpy()
        observed = int(np.isfinite(y).sum()); missing = 288 - observed
        ok = observed >= int(spec["minimum_observed_bins"]) and missing <= int(spec["maximum_interpolated_bins"])
        qcs.append({"scenario": name, "cycle": row.cycle, "SEQN": int(row.SEQN), "valid_days": int(row.valid_days),
                    "observed_bins": observed, "missing_bins": missing, "curve_eligible": bool(ok)})
        if ok:
            z = circular_interpolate(y)
            curves.append([row.cycle, int(row.SEQN), *z.tolist()])
    columns = ["cycle", "SEQN"] + [f"bin_{i:03d}" for i in range(288)]
    wide = pd.DataFrame(curves, columns=columns)
    qc = pd.DataFrame(qcs)
    if wide.empty or wide.duplicated(["cycle", "SEQN"]).any():
        raise RuntimeError(f"Invalid curve keys in {name}")
    yy = wide.iloc[:, 2:].to_numpy(dtype=float)
    if yy.shape[1] != 288 or not np.isfinite(yy).all() or (yy < 0).any():
        raise RuntimeError(f"Invalid curve matrix in {name}")
    atomic_csv_gz(wide, output / f"{name}_curves.csv.gz")
    atomic_csv_gz(qc, output / f"{name}_participant_qc.csv.gz")
    summary = {"scenario": name, "valid_day_minutes": int(spec["valid_day_minutes"]),
               "minimum_valid_days": int(spec["minimum_valid_days"]),
               "minimum_observed_bins": int(spec["minimum_observed_bins"]),
               "maximum_interpolated_bins": int(spec["maximum_interpolated_bins"]),
               "exclude_transition_minutes": bool(spec["exclude_transition_minutes"]),
               "valid_days": int(len(valid_days)), "participants_minimum_days": int(len(eligible_days)),
               "participants_curve_eligible": int(len(wide)), "median_valid_days": float(qc.loc[qc.curve_eligible, "valid_days"].median()),
               "median_missing_bins": float(qc.loc[qc.curve_eligible, "missing_bins"].median()),
               "maximum_missing_bins": int(qc.loc[qc.curve_eligible, "missing_bins"].max())}
    return wide, qc, summary


def main() -> None:
    ap = argparse.ArgumentParser(); ap.add_argument("project"); ap.add_argument("run_id")
    args = ap.parse_args(); root = Path(args.project).resolve()
    with (root / "config" / "stage12_accelerometer_sensitivity_contract.yml").open(encoding="utf-8") as h:
        contract = yaml.safe_load(h)
    if contract["status"] != "FROZEN_BEFORE_STAGE12_DXA_MODELS":
        raise RuntimeError("Stage 12 contract is not frozen")
    output = root / contract["outputs"]["derived_directory"] / args.run_id
    if output.exists():
        raise RuntimeError(f"Refusing to overwrite existing run directory: {output}")
    output.mkdir(parents=True)

    standard = aggregate_minutes(root, False)
    transition_excluded = aggregate_minutes(root, True)
    results, summaries = {}, []
    for name, spec in contract["scenarios"].items():
        bins = transition_excluded if spec["exclude_transition_minutes"] else standard
        wide, qc, sm = build_scenario(bins, name, spec, output)
        results[name] = wide
        summaries.append(sm)

    primary_old = pd.read_csv(root / "data_derived" / "curve_stage3" / "pax_person_curve_288.csv.gz")
    primary_new = results["primary_reproduction"]
    old_keys = set(map(tuple, primary_old[["cycle", "SEQN"]].itertuples(index=False, name=None)))
    new_keys = set(map(tuple, primary_new[["cycle", "SEQN"]].itertuples(index=False, name=None)))
    if old_keys != new_keys:
        raise RuntimeError("Primary reproduction participant keys differ from frozen Stage 3")
    a = primary_old.sort_values(["cycle", "SEQN"]).iloc[:, 2:].to_numpy(float)
    b = primary_new.sort_values(["cycle", "SEQN"]).iloc[:, 2:].to_numpy(float)
    maxerr = float(np.max(np.abs(a - b)))
    if maxerr > float(contract["validation_gates"]["primary_curve_max_absolute_error"]):
        raise RuntimeError(f"Primary curve reproduction error {maxerr}")

    primary_keys = old_keys
    flow = pd.DataFrame(summaries)
    flow["primary_overlap_n"] = [len(primary_keys & set(map(tuple, results[x][["cycle", "SEQN"]].itertuples(index=False, name=None)))) for x in flow.scenario]
    flow["new_vs_primary_n"] = [len(set(map(tuple, results[x][["cycle", "SEQN"]].itertuples(index=False, name=None))) - primary_keys) for x in flow.scenario]
    flow["excluded_vs_primary_n"] = [len(primary_keys - set(map(tuple, results[x][["cycle", "SEQN"]].itertuples(index=False, name=None)))) for x in flow.scenario]
    flow.to_csv(output / "accelerometer_sensitivity_cohort_flow.csv", index=False)
    files = sorted(output.glob("*"))
    manifest = {"status": "CURVES_PASS", "run_id": args.run_id, "primary_reproduction_max_abs_error": maxerr,
                "scenario_count_including_positive_control": len(results),
                "input_sha256": {f"cycle_{c}": sha256(root / "data_derived" / "pax_stage2" / "pax_minutes" / f"cycle_{c}.parquet") for c in ("G", "H")},
                "output_sha256": {p.name: sha256(p) for p in files if p.is_file()}}
    with (output / "curve_build_manifest.json").open("w", encoding="utf-8") as h:
        json.dump(manifest, h, indent=2)
    print(json.dumps(manifest, indent=2)); print(flow.to_string(index=False)); print("STAGE12_CURVES_PASS")


if __name__ == "__main__":
    main()
