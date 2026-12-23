#!/usr/bin/env python3
"""Stream one outcome-blind daily row for every frozen primary eligible day."""

import argparse
import importlib.util
import json
from functools import lru_cache
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq


ROOT = Path(os.environ.get("NHANES_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
KEY_COLUMNS = ["cycle", "SEQN", "day_calculated"]
MINUTE_COLUMNS = KEY_COLUMNS + ["weekday_calculated", "minute_of_day", "PAXMTSM", "is_wake_valid"]
CONTROL_COLUMNS = ["daily_mean_mims", "intensity_gradient", "M60"]
BATCH_SIZE = 250_000


@lru_cache(maxsize=None)
def load_module(relative_path, module_name):
    path = ROOT / relative_path
    spec = importlib.util.spec_from_file_location(module_name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def registry_components():
    registry = json.loads((ROOT / "config" / "feature_candidate_registry.json").read_text())
    components = [component for item in registry["candidates"] for component in item["components"]]
    if len(components) != 56 or len(set(components)) != 56:
        raise RuntimeError("frozen registry must define exactly 56 unique numeric components")
    rules = {component: item["missing_rule"] for item in registry["candidates"] for component in item["components"]}
    return components, rules


def require_columns(path, columns):
    parquet = pq.ParquetFile(path)
    missing = set(columns).difference(parquet.schema.names)
    if missing:
        raise RuntimeError(f"minute source missing required columns: {sorted(missing)}")
    return parquet


def project_paths():
    config = json.loads((ROOT / "config" / "paths.json").read_text())
    stage6 = ROOT / "results" / "stage6"
    return {
        "cycle_G": Path(config["pax_minutes_cycle_G"]),
        "cycle_H": Path(config["pax_minutes_cycle_H"]),
        "eligible_days": stage6 / "day_positive_minute_counts.parquet",
        "thresholds": stage6 / "feature_population_thresholds.json",
        "control_cache": ROOT / "results" / "stage5" / "primary_daily_intensity_cache.parquet",
        "control_qc": ROOT / "results" / "stage5" / "intensity_sensitivity_feature_qc.json",
        "output": stage6 / "daily_candidate_features.parquet",
        "qc": stage6 / "daily_candidate_feature_qc.json",
    }


def load_eligible_days(path):
    required = KEY_COLUMNS + ["positive_n"]
    frame = pd.read_parquet(path, columns=required)
    if frame.duplicated(KEY_COLUMNS).any():
        raise RuntimeError("frozen primary eligible-day source has duplicate keys")
    if len(frame) != 11781:
        raise RuntimeError(f"expected 11781 primary eligible days, found {len(frame)}")
    frame["day_key"] = frame["cycle"].astype(str) + ":" + frame["SEQN"].astype(str) + ":" + frame["day_calculated"].astype(str)
    if frame["day_key"].duplicated().any():
        raise RuntimeError("frozen primary eligible-day source has duplicate day_key values")
    return frame.sort_values(KEY_COLUMNS, kind="mergesort").reset_index(drop=True)


def load_thresholds_and_grid(threshold_path, qc_path):
    threshold_payload = json.loads(threshold_path.read_text())
    threshold = {name: float(threshold_payload[name]) for name in ("T75", "T90")}
    if not (np.isfinite(threshold["T75"]) and np.isfinite(threshold["T90"]) and threshold["T75"] < threshold["T90"]):
        raise RuntimeError("frozen thresholds must be finite with T75 < T90")
    control_qc = json.loads(qc_path.read_text())
    primary = control_qc["thresholds"]["primary_raw_quantity"]
    lower, upper = float(primary["lower"]), float(primary["upper"])
    if not (0 < lower < upper):
        raise RuntimeError("frozen primary control grid bounds are invalid")
    return threshold, np.geomspace(lower, upper, 25)


def _empty_components(components):
    return {component: float("nan") for component in components}


def daily_component_row(day, thresholds, gradient_grid):
    """Calculate registered daily components from all chronological minute rows for one day."""
    k = load_module("scripts/14_feature_kernels.py", "feature_kernels")
    control = load_module("scripts/10_build_intensity_sensitivity_features.py", "positive_control_kernels")
    components, _ = registry_components()
    required = {"minute_of_day", "PAXMTSM", "is_wake_valid"}
    missing = required.difference(day.columns)
    if missing:
        raise ValueError(f"day is missing required minute columns: {sorted(missing)}")
    minute = pd.to_numeric(day["minute_of_day"], errors="coerce").fillna(-1).to_numpy(dtype=int)
    values = pd.to_numeric(day["PAXMTSM"], errors="coerce").to_numpy(dtype=float)
    wake = day["is_wake_valid"].fillna(False).astype(bool).to_numpy()
    valid = wake & np.isfinite(values) & (values >= 0) & (minute >= 0) & (minute < 1440)
    masked = np.where(valid, values, np.nan)
    valid_values = values[valid]
    row = _empty_components(components)
    if len(valid_values) == 0:
        controls = {column: float("nan") for column in CONTROL_COLUMNS}
        return {"components": row, "controls": controls, "valid_values": valid_values}
    m_values = {minutes: k.mx(valid_values, minutes) for minutes in (5, 15, 30, 120, 240)}
    row.update({
        "TAIL_M05": m_values[5], "TAIL_M15": m_values[15], "TAIL_M30": m_values[30],
        "TAIL_M120": m_values[120], "TAIL_M240": m_values[240],
        "TAIL_SHARE15": k.top_share(valid_values, 15), "TAIL_SHARE30": k.top_share(valid_values, 30),
        "TAIL_SHARE120": k.top_share(valid_values, 120),
    })
    positive = valid_values[valid_values > 0]
    epsilon = 0.006
    row["TAIL_LOGRATIO_M15_M120"] = np.log((m_values[15] + epsilon) / (m_values[120] + epsilon)) if np.isfinite(m_values[15]) and np.isfinite(m_values[120]) else np.nan
    row["TAIL_LOGRATIO_M30_M120"] = np.log((m_values[30] + epsilon) / (m_values[120] + epsilon)) if np.isfinite(m_values[30]) and np.isfinite(m_values[120]) else np.nan
    if len(positive):
        p50, p90, p95 = np.quantile(positive, [0.50, 0.90, 0.95], method="linear")
        row["TAIL_LOGRATIO_P90_P50"] = float(np.log((p90 + epsilon) / (p50 + epsilon)))
        row["TAIL_LOGRATIO_P95_P50"] = float(np.log((p95 + epsilon) / (p50 + epsilon)))
    for label, threshold in (("T75", thresholds["T75"]), ("T90", thresholds["T90"])):
        frag = k.fragmentation_metrics(masked, minute, threshold)
        row[f"FRAG_MINUTES_{label}"] = float(frag["minutes"])
        row[f"FRAG_BOUT_COUNT_{label}"] = float(frag["bout_count"])
        row[f"FRAG_MEAN_BOUT_{label}"] = float(frag["mean_bout"])
        row[f"FRAG_MAX_BOUT_{label}"] = float(frag["max_bout"])
        row[f"FRAG_TRANSITION_RATE_{label}"] = float(frag["transition_rate"])
    distribution = k.distribution_metrics(valid_values)
    row.update({
        "DIST_GINI_ALL": distribution["gini_all"], "DIST_GINI_POS": distribution["gini_pos"],
        "DIST_ENTROPY_CONTRIB": distribution["entropy"], "DIST_HHI_CONTRIB": distribution["hhi"],
        "DIST_ZERO_SHARE": distribution["zero_share"], "DIST_CV_POS": distribution["cv_pos"],
        "DIST_LOG_SKEW": distribution["log_skew"], "DIST_LOG_KURT": distribution["log_kurt"],
    })
    timing = k.timing_metrics(values, minute, valid)
    row.update({
        "TIME_SHARE_00_06": timing["shares"][0], "TIME_SHARE_06_12": timing["shares"][1],
        "TIME_SHARE_12_18": timing["shares"][2], "TIME_SHARE_18_24": timing["shares"][3],
        "TIME_CONCENTRATION": timing["concentration"], "TIME_ACROPHASE_SIN": timing["sin"],
        "TIME_ACROPHASE_COS": timing["cos"], "TIME_PEAK3H_PHASE_SIN": timing["peak_sin"],
        "TIME_PEAK3H_PHASE_COS": timing["peak_cos"], "TIME_DAYPART_ENTROPY": timing["entropy"],
    })
    for scale in (5, 15, 30, 60):
        metric = k.multiscale_metrics(values, minute, valid, scale)
        row[f"SCALE_CV_{scale:02d}"] = metric["cv"]
        row[f"SCALE_TOP10_{scale:02d}"] = metric["top10_share"]
    controls = {
        "daily_mean_mims": float(valid_values.mean()) if len(valid_values) else np.nan,
        "intensity_gradient": control.intensity_gradient(valid_values, gradient_grid),
        "M60": k.mx(valid_values, 60),
    }
    return {"components": row, "controls": controls, "valid_values": valid_values}


def _strict_mean(values):
    values = np.asarray(values, dtype=float)
    return float(values.mean()) if len(values) and np.isfinite(values).all() else np.nan


def add_day_variability(frame):
    day_columns = [
        "DAY_CV_QUANTITY", "DAY_SD_GRADIENT", "DAY_SD_M60", "DAY_RANGE_QUANTITY_REL",
        "DAY_SUCCESSIVE_DIFF_QUANTITY", "DAY_WEEKEND_DIFF_QUANTITY", "DAY_WEEKEND_DIFF_GRADIENT", "DAY_WEEKEND_DIFF_M60",
    ]
    for column in day_columns:
        frame[column] = np.nan
    for _, index in frame.groupby(["cycle", "SEQN"], sort=False).groups.items():
        group = frame.loc[index].sort_values("day_calculated", kind="mergesort")
        quantity = group["daily_mean_mims"].to_numpy(float)
        gradient = group["intensity_gradient"].to_numpy(float)
        m60 = group["M60"].to_numpy(float)
        quantity_mean = _strict_mean(quantity)
        if np.isfinite(quantity_mean) and quantity_mean > 0 and len(quantity) >= 2:
            frame.loc[index, "DAY_CV_QUANTITY"] = np.std(quantity, ddof=1) / quantity_mean
            frame.loc[index, "DAY_RANGE_QUANTITY_REL"] = (np.max(quantity) - np.min(quantity)) / quantity_mean
            adjacent = np.diff(group["day_calculated"].to_numpy(int)) == 1
            if adjacent.any():
                frame.loc[index, "DAY_SUCCESSIVE_DIFF_QUANTITY"] = np.mean(np.abs(np.diff(quantity)[adjacent])) / quantity_mean
        if len(gradient) >= 2 and np.isfinite(gradient).all():
            frame.loc[index, "DAY_SD_GRADIENT"] = np.std(gradient, ddof=1)
        if len(m60) >= 2 and np.isfinite(m60).all():
            frame.loc[index, "DAY_SD_M60"] = np.std(m60, ddof=1)
        weekend = group["weekday_calculated"].to_numpy(int) >= 6
        for source, target in ((quantity, "DAY_WEEKEND_DIFF_QUANTITY"), (gradient, "DAY_WEEKEND_DIFF_GRADIENT"), (m60, "DAY_WEEKEND_DIFF_M60")):
            if np.isfinite(source).all() and weekend.any() and (~weekend).any():
                frame.loc[index, target] = source[weekend].mean() - source[~weekend].mean()
    return frame


def attach_frozen_positive_controls(frame, cache):
    """Attach frozen daily controls by key; this helper is used only for mapping checks."""
    required = {"day_key", *CONTROL_COLUMNS}
    missing = required.difference(cache.columns)
    if missing or cache["day_key"].duplicated().any():
        raise RuntimeError("frozen positive-control cache is invalid")
    result = frame.copy()
    frozen = cache.loc[:, ["day_key"] + CONTROL_COLUMNS]
    for column in CONTROL_COLUMNS:
        if column not in result:
            result[column] = np.nan
    result = result.drop(columns=CONTROL_COLUMNS).merge(frozen, on="day_key", how="left", validate="one_to_one")
    return result


def validate_positive_controls(frame, cache):
    required = {"day_key", *CONTROL_COLUMNS}
    if required.difference(frame.columns) or required.difference(cache.columns):
        raise RuntimeError("positive-control columns are missing")
    if frame["day_key"].duplicated().any() or cache["day_key"].duplicated().any():
        raise RuntimeError("positive-control keys must be unique")
    paired = cache.loc[:, ["day_key"] + CONTROL_COLUMNS].merge(frame.loc[:, ["day_key"] + CONTROL_COLUMNS], on="day_key", how="left", suffixes=("_frozen", "_rebuilt"), validate="one_to_one")
    if paired[[f"{column}_rebuilt" for column in CONTROL_COLUMNS]].isna().all(axis=None):
        raise RuntimeError("positive-control mismatch: no frozen cache keys were rebuilt")
    summary = {}
    for column in CONTROL_COLUMNS:
        frozen = paired[f"{column}_frozen"].to_numpy(float)
        rebuilt = paired[f"{column}_rebuilt"].to_numpy(float)
        mask_match = np.array_equal(np.isnan(frozen), np.isnan(rebuilt))
        finite = np.isfinite(frozen) & np.isfinite(rebuilt)
        maximum = float(np.max(np.abs(frozen[finite] - rebuilt[finite]))) if finite.any() else 0.0
        if not mask_match or maximum > 1e-10:
            raise RuntimeError(f"positive-control mismatch for {column}: mask_match={mask_match}, max_error={maximum}")
        summary[column] = {"frozen_day_count": int(len(frozen)), "finite_pair_count": int(finite.sum()), "missing_mask_match": bool(mask_match), "max_abs_error": maximum}
    return summary


def validate_output_contract(frame, expected_keys, components):
    if frame["day_key"].duplicated().any():
        raise RuntimeError("daily output has duplicate day_key values")
    observed = set(frame["day_key"])
    if observed != set(expected_keys):
        raise RuntimeError(f"daily output keys mismatch: expected {len(expected_keys)}, observed {len(observed)}")
    if set(components).difference(frame.columns):
        raise RuntimeError("daily output is missing registered components")
    if len(frame) != len(expected_keys):
        raise RuntimeError("daily output row count is inconsistent with primary eligible days")


def component_qc(frame, components, rules):
    report = {}
    for component in components:
        values = pd.to_numeric(frame[component], errors="coerce").to_numpy(float)
        finite = np.isfinite(values)
        missing = int((~finite).sum())
        report[component] = {
            "finite_n": int(finite.sum()), "missing_n": missing,
            "missing_rate": float(missing / len(values)),
            "finite_min": float(values[finite].min()) if finite.any() else None,
            "finite_max": float(values[finite].max()) if finite.any() else None,
            "failure_reasons": {rules[component]: missing} if missing else {},
        }
    return report


def stream_daily_rows(paths, eligible, thresholds, gradient_grid):
    eligible_keys = set(eligible["day_key"])
    rows = []
    current_key = None
    current_parts = []
    seen = set()

    def flush():
        nonlocal current_key, current_parts
        if current_key is None:
            return
        if current_key in seen:
            raise RuntimeError(f"minute stream revisited primary day {current_key}")
        day = pd.concat(current_parts, ignore_index=True)
        result = daily_component_row(day, thresholds, gradient_grid)
        cycle, seqn, day_number = current_key
        row = {"cycle": cycle, "SEQN": seqn, "day_calculated": day_number, "day_key": f"{cycle}:{seqn}:{day_number}", "weekday_calculated": int(day["weekday_calculated"].iloc[0]), **result["components"], **result["controls"]}
        rows.append(row)
        seen.add(current_key)
        current_key = None
        current_parts = []

    for label in ("cycle_G", "cycle_H"):
        parquet = require_columns(paths[label], MINUTE_COLUMNS)
        for batch in parquet.iter_batches(columns=MINUTE_COLUMNS, batch_size=BATCH_SIZE):
            frame = batch.to_pandas()
            frame["day_key"] = frame["cycle"].astype(str) + ":" + frame["SEQN"].astype(str) + ":" + frame["day_calculated"].astype(str)
            frame = frame.loc[frame["day_key"].isin(eligible_keys)]
            for key, day in frame.groupby(KEY_COLUMNS, sort=False):
                normalized = (str(key[0]), int(key[1]), int(key[2]))
                if current_key is not None and normalized != current_key:
                    flush()
                current_key = normalized
                current_parts.append(day.drop(columns="day_key"))
    flush()
    expected = {(str(row.cycle), int(row.SEQN), int(row.day_calculated)) for row in eligible.loc[:, KEY_COLUMNS].itertuples(index=False)}
    if seen != expected:
        raise RuntimeError(f"minute stream silently dropped primary days: expected {len(expected)}, observed {len(seen)}")
    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()
    paths = project_paths()
    if (paths["output"].exists() or paths["qc"].exists()) and not args.overwrite:
        raise RuntimeError("refusing to overwrite an existing daily feature artifact; use --overwrite only after review")
    components, rules = registry_components()
    eligible = load_eligible_days(paths["eligible_days"])
    thresholds, gradient_grid = load_thresholds_and_grid(paths["thresholds"], paths["control_qc"])
    daily = stream_daily_rows(paths, eligible, thresholds, gradient_grid)
    daily = add_day_variability(daily)
    daily = daily.sort_values(KEY_COLUMNS, kind="mergesort").reset_index(drop=True)
    validate_output_contract(daily, set(eligible["day_key"]), components)
    cache = pd.read_parquet(paths["control_cache"], columns=["day_key"] + CONTROL_COLUMNS)
    control_qc = validate_positive_controls(daily, cache)
    output = daily.loc[:, KEY_COLUMNS + ["day_key"] + components + CONTROL_COLUMNS]
    paths["output"].parent.mkdir(parents=True, exist_ok=True)
    output.to_parquet(paths["output"], index=False)
    payload = {
        "status": "pass", "eligible_day_count": int(len(eligible)), "output_row_count": int(len(output)),
        "registered_component_count": len(components), "thresholds": thresholds,
        "positive_controls": control_qc, "component_qc": component_qc(output, components, rules),
        "output_columns": list(output.columns),
        "no_silent_day_drop": bool(set(output["day_key"]) == set(eligible["day_key"])),
    }
    paths["qc"].write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"status": "pass", "rows": len(output), "components": len(components), "thresholds": thresholds}, sort_keys=True))


if __name__ == "__main__":
    main()
