#!/usr/bin/env python3
"""Aggregate registered daily activity candidates and apply outcome-blind QC."""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd


ROOT = Path(os.environ.get("NHANES_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
KEY_COLUMNS = ["cycle", "SEQN"]
DAY_KEY_COLUMNS = ["cycle", "SEQN", "day_calculated"]
BASELINE_COLUMNS = ["quantity_z", "intensity_gradient_z", "M60_z"]
WEIGHT_COLUMN = "WTMEC4YR"
ROSTER_COLUMNS = [
    "cycle", "SEQN", "SDMVSTRA", "SDMVPSU", "WTMEC2YR", "WTMEC4YR",
    "age_years_exam", "RIAGENDR", "RIDRETH3", "INDFMPIR", "RIDEXMON",
    *BASELINE_COLUMNS,
]
POOLED_COVERAGE_MINIMUM = 0.90
CYCLE_COVERAGE_MINIMUM = 0.85
CYCLE_UNIQUE_MINIMUM = 20
BASELINE_R2_MAXIMUM = 0.98
VARIANCE_RELATIVE_MINIMUM = 1e-6
REPRODUCIBILITY_TOLERANCE = 1e-10


def json_safe(value):
    """Convert unavailable numeric diagnostics to strict-JSON null values."""
    if isinstance(value, dict):
        return {str(key): json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_safe(item) for item in value]
    if isinstance(value, (float, np.floating)):
        return float(value) if np.isfinite(value) else None
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    if isinstance(value, (int, np.integer)):
        return int(value)
    return value


def strict_equal_day_mean(values: Iterable[float]) -> float:
    numeric = pd.to_numeric(pd.Series(values), errors="coerce").to_numpy(dtype=float)
    if len(numeric) == 0 or not np.isfinite(numeric).all():
        return float("nan")
    return float(numeric.mean())


def registry_mapping(registry: dict, expected_units: int = 54, expected_components: int = 56) -> pd.DataFrame:
    candidates = registry.get("candidates", [])
    ids = [candidate.get("candidate_id") for candidate in candidates]
    if len(candidates) != expected_units or len(set(ids)) != expected_units:
        raise RuntimeError(f"registry must define exactly {expected_units} unique candidate units")
    rows = []
    for candidate in candidates:
        components = candidate.get("components", [])
        if not components:
            raise RuntimeError(f"candidate {candidate.get('candidate_id')} has no components")
        units = candidate.get("units")
        if not isinstance(units, dict) or set(units) != set(components):
            raise RuntimeError(f"candidate {candidate['candidate_id']} units must exactly cover its components")
        if "df" in candidate and int(candidate["df"]) != len(components):
            raise RuntimeError(f"candidate {candidate['candidate_id']} df/component mismatch")
        for component_index, component in enumerate(components, start=1):
            rows.append(
                {
                    "candidate_id": candidate["candidate_id"],
                    "component": component,
                    "component_index": component_index,
                    "candidate_df": len(components),
                    "unit": units[component],
                }
            )
    component_names = [row["component"] for row in rows]
    if len(rows) != expected_components or len(set(component_names)) != expected_components:
        raise RuntimeError(f"registry must map to exactly {expected_components} unique components")
    return pd.DataFrame(rows)


def transform_values(values: Iterable[float], transform: str) -> np.ndarray:
    values = pd.to_numeric(pd.Series(values), errors="coerce").to_numpy(dtype=float)
    result = values.copy()
    if transform in {"raw", "raw proportion", "defined log ratio", "two-component block"}:
        return result
    if transform == "log1p":
        valid = np.isfinite(values) & (values >= 0)
        result[:] = np.nan
        result[valid] = np.log1p(values[valid])
        return result
    if transform == "log1p(1000*HHI)":
        valid = np.isfinite(values) & (values >= 0)
        result[:] = np.nan
        result[valid] = np.log1p(1000.0 * values[valid])
        return result
    raise RuntimeError(f"unsupported frozen transform: {transform}")


def aggregate_person_components(daily: pd.DataFrame, registry: dict) -> pd.DataFrame:
    missing_keys = set(DAY_KEY_COLUMNS).difference(daily.columns)
    if missing_keys:
        raise RuntimeError(f"daily input missing keys: {sorted(missing_keys)}")
    if daily.duplicated(DAY_KEY_COLUMNS).any():
        raise RuntimeError("daily input has duplicate required-day keys")
    expected_units = len(registry.get("candidates", []))
    expected_components = sum(len(candidate.get("components", [])) for candidate in registry.get("candidates", []))
    mapping = registry_mapping(registry, expected_units, expected_components)
    missing_components = set(mapping["component"]).difference(daily.columns)
    if missing_components:
        raise RuntimeError(f"daily input missing registered components: {sorted(missing_components)}")
    transformed = daily.loc[:, DAY_KEY_COLUMNS].copy()
    metadata = {candidate["candidate_id"]: candidate for candidate in registry["candidates"]}
    for row in mapping.itertuples(index=False):
        transformed[f"{row.component}_raw"] = transform_values(
            daily[row.component], metadata[row.candidate_id]["transform"]
        )
    raw_columns = [f"{component}_raw" for component in mapping["component"]]
    grouped = transformed.groupby(KEY_COLUMNS, sort=False, observed=True)
    person = grouped[raw_columns].agg(strict_equal_day_mean).reset_index()
    return person.sort_values(KEY_COLUMNS, kind="mergesort").reset_index(drop=True)


def weighted_mean_sd(values: Iterable[float], weights: Iterable[float]) -> tuple[float, float]:
    values = np.asarray(values, dtype=float)
    weights = np.asarray(weights, dtype=float)
    keep = np.isfinite(values) & np.isfinite(weights) & (weights > 0)
    if not keep.any():
        return float("nan"), float("nan")
    x, w = values[keep], weights[keep]
    total = float(w.sum())
    mean = float(np.dot(w, x) / total)
    variance = float(np.dot(w, np.square(x - mean)) / total)
    return mean, float(np.sqrt(max(0.0, variance)))


def standardize(values: Iterable[float], mean: float, sd: float) -> np.ndarray:
    values = np.asarray(values, dtype=float)
    result = np.full(values.shape, np.nan, dtype=float)
    if not (np.isfinite(mean) and np.isfinite(sd) and sd > 0):
        return result
    finite = np.isfinite(values)
    result[finite] = (values[finite] - mean) / sd
    return result


def weighted_multivariate_r2(response: np.ndarray, baseline: np.ndarray, weights: Iterable[float]) -> float:
    response = np.asarray(response, dtype=float)
    baseline = np.asarray(baseline, dtype=float)
    weights = np.asarray(weights, dtype=float)
    if response.ndim == 1:
        response = response[:, None]
    if baseline.ndim == 1:
        baseline = baseline[:, None]
    if len(response) != len(baseline) or len(response) != len(weights):
        raise ValueError("response, baseline, and weights must have matching rows")
    keep = (
        np.isfinite(response).all(axis=1)
        & np.isfinite(baseline).all(axis=1)
        & np.isfinite(weights)
        & (weights > 0)
    )
    if int(keep.sum()) <= baseline.shape[1] + 1:
        return float("nan")
    y, x, w = response[keep].copy(), baseline[keep], weights[keep]
    for column in range(y.shape[1]):
        mean, sd = weighted_mean_sd(y[:, column], w)
        if not np.isfinite(sd) or sd <= 0:
            return float("nan")
        y[:, column] = (y[:, column] - mean) / sd
    design = np.column_stack([np.ones(len(x)), x])
    sqrt_weight = np.sqrt(w)[:, None]
    coefficients, _, _, _ = np.linalg.lstsq(design * sqrt_weight, y * sqrt_weight, rcond=None)
    residual = y - design @ coefficients
    sse = float(np.sum(w[:, None] * np.square(residual)))
    centered = y - np.average(y, axis=0, weights=w)
    sst = float(np.sum(w[:, None] * np.square(centered)))
    if not np.isfinite(sst) or sst <= 0:
        return float("nan")
    return float(np.clip(1.0 - sse / sst, 0.0, 1.0))


def qc_decision(coverage: float, cycle_min: float, unique_n: int, mean: float, sd: float, baseline_r2: float) -> str:
    if not np.isfinite(coverage) or coverage < POOLED_COVERAGE_MINIMUM:
        return "EXCLUDE_POOLED_COVERAGE"
    if not np.isfinite(cycle_min) or cycle_min < CYCLE_COVERAGE_MINIMUM:
        return "EXCLUDE_CYCLE_COVERAGE"
    if int(unique_n) < CYCLE_UNIQUE_MINIMUM:
        return "EXCLUDE_CYCLE_UNIQUE_VALUES"
    threshold = VARIANCE_RELATIVE_MINIMUM * max(1.0, abs(mean)) if np.isfinite(mean) else float("inf")
    if not np.isfinite(sd) or sd <= threshold:
        return "EXCLUDE_NEAR_ZERO_VARIANCE"
    if not np.isfinite(baseline_r2):
        return "EXCLUDE_BASELINE_R2_UNAVAILABLE"
    if baseline_r2 >= BASELINE_R2_MAXIMUM:
        return "EXCLUDE_BASELINE_R2"
    return "ELIGIBLE"


def candidate_decision(component_rows: list[dict], baseline_r2: float) -> tuple[str, str]:
    for row in component_rows:
        reason = row["qc_reason"]
        if reason != "ELIGIBLE":
            if len(component_rows) == 1:
                return "EXCLUDED", reason
            suffix = reason.removeprefix("EXCLUDE_")
            return "EXCLUDED", f"EXCLUDE_COMPONENT_{row['component']}_{suffix}"
    if not np.isfinite(baseline_r2):
        return "EXCLUDED", "EXCLUDE_BASELINE_R2_UNAVAILABLE"
    if baseline_r2 >= BASELINE_R2_MAXIMUM:
        return "EXCLUDED", "EXCLUDE_BASELINE_R2"
    return "ELIGIBLE", "ELIGIBLE"


def _weighted_correlation(x: np.ndarray, y: np.ndarray, weights: np.ndarray) -> tuple[float, int]:
    keep = np.isfinite(x) & np.isfinite(y) & np.isfinite(weights) & (weights > 0)
    n = int(keep.sum())
    if n < 2:
        return float("nan"), n
    xv, yv, w = x[keep], y[keep], weights[keep]
    mx, sx = weighted_mean_sd(xv, w)
    my, sy = weighted_mean_sd(yv, w)
    if sx <= 0 or sy <= 0:
        return float("nan"), n
    covariance = float(np.dot(w, (xv - mx) * (yv - my)) / w.sum())
    return float(np.clip(covariance / (sx * sy), -1.0, 1.0)), n


def correlation_condition_diagnostics(frame: pd.DataFrame, columns: list[str], weight_column: str) -> dict:
    if not columns:
        return {
            "component_order": [], "weighted_correlation": [], "pairwise_finite_n": [],
            "complete_case_n": 0, "condition_index": None, "diagnostic_triggered": False,
        }
    weights = frame[weight_column].to_numpy(dtype=float)
    matrix = np.full((len(columns), len(columns)), np.nan, dtype=float)
    counts = np.zeros((len(columns), len(columns)), dtype=int)
    for i, left in enumerate(columns):
        for j in range(i, len(columns)):
            correlation, n = _weighted_correlation(
                frame[left].to_numpy(dtype=float), frame[columns[j]].to_numpy(dtype=float), weights
            )
            matrix[i, j] = matrix[j, i] = correlation
            counts[i, j] = counts[j, i] = n
    values = frame[columns].to_numpy(dtype=float)
    complete = np.isfinite(values).all(axis=1) & np.isfinite(weights) & (weights > 0)
    condition_index = None
    if int(complete.sum()) > len(columns):
        standardized = np.empty((int(complete.sum()), len(columns)), dtype=float)
        complete_weights = weights[complete]
        valid_condition = True
        for j in range(len(columns)):
            mean, sd = weighted_mean_sd(values[complete, j], complete_weights)
            if not np.isfinite(sd) or sd <= 0:
                valid_condition = False
                break
            standardized[:, j] = (values[complete, j] - mean) / sd
        if valid_condition:
            correlation = (standardized * complete_weights[:, None]).T @ standardized / complete_weights.sum()
            eigenvalues = np.linalg.eigvalsh((correlation + correlation.T) / 2.0)
            largest, smallest = float(eigenvalues[-1]), float(eigenvalues[0])
            condition_index = float(np.sqrt(largest / smallest)) if smallest > 1e-12 else None
    triggered = condition_index is None or condition_index >= 30.0
    return {
        "component_order": columns,
        "weighted_correlation": [[None if not np.isfinite(value) else float(value) for value in row] for row in matrix],
        "pairwise_finite_n": counts.tolist(),
        "complete_case_n": int(complete.sum()),
        "condition_index": condition_index,
        "diagnostic_trigger_threshold": 30.0,
        "diagnostic_triggered": bool(triggered),
        "deletion_applied": False,
        "interpretation": "reported only; candidate-candidate correlation does not exclude at the outcome-blind gate",
    }


def _component_metrics(person: pd.DataFrame, component: str, apply_baseline_r2: bool) -> dict:
    raw_column = f"{component}_raw"
    values = person[raw_column].to_numpy(dtype=float)
    weights = person[WEIGHT_COLUMN].to_numpy(dtype=float)
    finite = np.isfinite(values)
    cycle_coverages = {}
    cycle_unique = {}
    for cycle in sorted(person["cycle"].astype(str).unique()):
        subset = person["cycle"].astype(str).to_numpy() == cycle
        cycle_values = values[subset]
        cycle_coverages[cycle] = float(np.isfinite(cycle_values).mean()) if subset.any() else float("nan")
        cycle_unique[cycle] = int(pd.Series(cycle_values[np.isfinite(cycle_values)]).nunique(dropna=True))
    mean, sd = weighted_mean_sd(values, weights)
    scalar_r2 = weighted_multivariate_r2(values[:, None], person[BASELINE_COLUMNS].to_numpy(float), weights)
    coverage = float(finite.mean())
    cycle_min_coverage = min(cycle_coverages.values())
    cycle_min_unique = min(cycle_unique.values())
    reason = qc_decision(
        coverage, cycle_min_coverage, cycle_min_unique, mean, sd,
        scalar_r2 if apply_baseline_r2 else 0.0,
    )
    finite_values = values[finite]
    quantiles = (
        {str(probability): float(np.quantile(finite_values, probability)) for probability in (0.01, 0.25, 0.5, 0.75, 0.99)}
        if len(finite_values) else {}
    )
    return {
        "component": component,
        "raw_column": raw_column,
        "pooled_finite_n": int(finite.sum()),
        "pooled_missing_n": int((~finite).sum()),
        "pooled_coverage": coverage,
        "cycle_coverage": cycle_coverages,
        "cycle_unique_n": cycle_unique,
        "cycle_min_coverage": float(cycle_min_coverage),
        "cycle_min_unique_n": int(cycle_min_unique),
        "weighted_mean": mean,
        "weighted_sd": sd,
        "component_baseline_r2": scalar_r2,
        "quantiles": quantiles,
        "finite_min": float(finite_values.min()) if len(finite_values) else None,
        "finite_max": float(finite_values.max()) if len(finite_values) else None,
        "qc_reason": reason,
    }


def apply_qc_and_scales(person: pd.DataFrame, registry: dict) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict]:
    candidates = registry["candidates"]
    component_records = []
    ledger_records = []
    output = person.copy()
    candidate_component_metrics = {}
    for candidate in candidates:
        components = candidate["components"]
        metrics = [
            _component_metrics(output, component, apply_baseline_r2=(len(components) == 1))
            for component in components
        ]
        response = output[[f"{component}_raw" for component in components]].to_numpy(float)
        baseline_r2 = weighted_multivariate_r2(
            response, output[BASELINE_COLUMNS].to_numpy(float), output[WEIGHT_COLUMN].to_numpy(float)
        )
        status, reason = candidate_decision(metrics, baseline_r2)
        candidate_component_metrics[candidate["candidate_id"]] = metrics
        for index, metric in enumerate(metrics, start=1):
            component = metric["component"]
            z_column = f"{component}_z" if status == "ELIGIBLE" else ""
            if status == "ELIGIBLE":
                output[z_column] = standardize(
                    output[metric["raw_column"]].to_numpy(float), metric["weighted_mean"], metric["weighted_sd"]
                )
            component_records.append(
                {
                    "registry_version": registry.get("registry_version", ""),
                    "candidate_id": candidate["candidate_id"],
                    "family": candidate.get("family", ""),
                    "candidate_df": int(candidate.get("df", len(components))),
                    "component_index": index,
                    "component": component,
                    "unit": candidate["units"][component],
                    "formula": candidate.get("formula", ""),
                    "transform": candidate.get("transform", ""),
                    "aggregation": candidate.get("aggregation", ""),
                    "missing_rule": candidate.get("missing_rule", ""),
                    "raw_column": metric["raw_column"],
                    "z_column": z_column,
                    "status": status,
                    "reason": reason,
                    "pooled_coverage": metric["pooled_coverage"],
                    "cycle_G_coverage": metric["cycle_coverage"].get("G", np.nan),
                    "cycle_H_coverage": metric["cycle_coverage"].get("H", np.nan),
                    "cycle_min_unique_n": metric["cycle_min_unique_n"],
                    "weighted_mean": metric["weighted_mean"],
                    "weighted_sd": metric["weighted_sd"],
                    "component_baseline_r2": metric["component_baseline_r2"],
                    "candidate_baseline_multivariate_r2": baseline_r2,
                }
            )
        ledger_records.append(
            {
                "candidate_id": candidate["candidate_id"],
                "family": candidate.get("family", ""),
                "df": int(candidate.get("df", len(components))),
                "components": "|".join(components),
                "pooled_coverage_min": min(metric["pooled_coverage"] for metric in metrics),
                "cycle_G_coverage_min": min(metric["cycle_coverage"].get("G", np.nan) for metric in metrics),
                "cycle_H_coverage_min": min(metric["cycle_coverage"].get("H", np.nan) for metric in metrics),
                "cycle_min_coverage": min(metric["cycle_min_coverage"] for metric in metrics),
                "cycle_min_unique_n": min(metric["cycle_min_unique_n"] for metric in metrics),
                "weighted_mean_by_component": json.dumps({m["component"]: m["weighted_mean"] for m in metrics}, sort_keys=True),
                "weighted_sd_by_component": json.dumps({m["component"]: m["weighted_sd"] for m in metrics}, sort_keys=True),
                "weighted_baseline_r2": baseline_r2,
                "status": status,
                "reason": reason,
            }
        )
    dictionary = pd.DataFrame(component_records)
    ledger = pd.DataFrame(ledger_records)
    if len(dictionary) != 56 or dictionary["component"].nunique() != 56:
        raise RuntimeError("candidate dictionary must contain exactly 56 unique component rows")
    if len(ledger) != 54 or ledger["candidate_id"].nunique() != 54:
        raise RuntimeError("candidate exclusion ledger must contain exactly 54 unique candidate rows")
    if not (ledger["reason"].eq("ELIGIBLE") == ledger["status"].eq("ELIGIBLE")).all():
        raise RuntimeError("each candidate must have exactly one status-consistent transparent reason")
    eligible_columns = dictionary.loc[dictionary["status"].eq("ELIGIBLE"), "z_column"].tolist()
    diagnostics = correlation_condition_diagnostics(output, eligible_columns, WEIGHT_COLUMN)
    return output, dictionary, ledger, {"components": candidate_component_metrics, "correlation_condition": diagnostics}


def compare_reproduced_outputs(
    left: pd.DataFrame,
    right: pd.DataFrame,
    left_ledger: pd.DataFrame,
    right_ledger: pd.DataFrame,
    tolerance: float = REPRODUCIBILITY_TOLERANCE,
) -> dict:
    if list(left.columns) != list(right.columns):
        raise RuntimeError("reproduction column mismatch")
    if not left[KEY_COLUMNS].equals(right[KEY_COLUMNS]):
        raise RuntimeError("reproduction key mismatch")
    numeric_columns = [column for column in left.columns if pd.api.types.is_numeric_dtype(left[column])]
    maximum_error = 0.0
    for column in numeric_columns:
        a, b = left[column].to_numpy(float), right[column].to_numpy(float)
        if not np.array_equal(np.isnan(a), np.isnan(b)):
            raise RuntimeError(f"reproduction missing-mask mismatch: {column}")
        finite = np.isfinite(a) & np.isfinite(b)
        error = float(np.max(np.abs(a[finite] - b[finite]))) if finite.any() else 0.0
        maximum_error = max(maximum_error, error)
    if maximum_error > tolerance:
        raise RuntimeError(f"reproduction numeric maximum error {maximum_error} exceeds {tolerance}")
    decision_columns = ["candidate_id", "status", "reason"]
    if not left_ledger[decision_columns].equals(right_ledger[decision_columns]):
        raise RuntimeError("reproduction eligibility decision mismatch")
    return {
        "pass": True,
        "key_match": True,
        "missing_mask_match": True,
        "eligibility_decision_match": True,
        "numeric_max_abs_error": maximum_error,
        "tolerance": tolerance,
    }


def compare_output_directories(left_dir: Path, right_dir: Path) -> dict:
    left = pd.read_parquet(left_dir / "candidate_features.parquet")
    right = pd.read_parquet(right_dir / "candidate_features.parquet")
    left_ledger = pd.read_csv(left_dir / "candidate_exclusion_ledger.csv")
    right_ledger = pd.read_csv(right_dir / "candidate_exclusion_ledger.csv")
    summary = compare_reproduced_outputs(left, right, left_ledger, right_ledger)
    left_dictionary = pd.read_csv(left_dir / "candidate_feature_dictionary.csv")
    right_dictionary = pd.read_csv(right_dir / "candidate_feature_dictionary.csv")
    if not left_dictionary.equals(right_dictionary):
        raise RuntimeError("reproduction dictionary mismatch")
    left_qc = json.loads((left_dir / "candidate_feature_qc.json").read_text())
    right_qc = json.loads((right_dir / "candidate_feature_qc.json").read_text())
    if left_qc != right_qc:
        raise RuntimeError("reproduction QC JSON mismatch")
    summary["dictionary_match"] = True
    summary["qc_match"] = True
    return summary


def _write_csv(frame: pd.DataFrame, path: Path) -> None:
    frame.to_csv(path, index=False, lineterminator="\n", float_format="%.17g")


def build(output_dir: Path, overwrite: bool = False) -> dict:
    registry_path = ROOT / "config" / "feature_candidate_registry.json"
    roster_path = ROOT / "results" / "stage6" / "feature_discovery_roster.csv"
    daily_path = ROOT / "results" / "stage6" / "daily_candidate_features.parquet"
    registry = json.loads(registry_path.read_text())
    mapping = registry_mapping(registry)
    roster = pd.read_csv(roster_path)
    if list(roster.columns) != ROSTER_COLUMNS:
        raise RuntimeError("opaque roster columns differ from the frozen allowlist")
    if len(roster) != 1830 or roster.duplicated(KEY_COLUMNS).any():
        raise RuntimeError("opaque roster must contain 1,830 unique participant keys")
    if not np.isfinite(roster[WEIGHT_COLUMN].to_numpy(float)).all() or (roster[WEIGHT_COLUMN] <= 0).any():
        raise RuntimeError("four-year MEC weights must be finite and positive")
    daily_columns = DAY_KEY_COLUMNS + ["day_key"] + mapping["component"].tolist() + [
        "daily_mean_mims", "intensity_gradient", "M60"
    ]
    daily = pd.read_parquet(daily_path, columns=daily_columns)
    if len(daily) != 11781 or daily.duplicated(DAY_KEY_COLUMNS).any() or daily["day_key"].duplicated().any():
        raise RuntimeError("daily candidates must contain 11,781 unique required-day keys")
    roster_keys = set(map(tuple, roster[KEY_COLUMNS].itertuples(index=False, name=None)))
    daily_keys = set(map(tuple, daily[KEY_COLUMNS].itertuples(index=False, name=None)))
    if not daily_keys.issubset(roster_keys):
        raise RuntimeError("daily candidates contain participants outside the opaque roster")
    aggregated = aggregate_person_components(daily, registry)
    person = roster.merge(aggregated, on=KEY_COLUMNS, how="left", validate="one_to_one", sort=False)
    if len(person) != 1830 or person.duplicated(KEY_COLUMNS).any() or set(map(tuple, person[KEY_COLUMNS].itertuples(index=False, name=None))) != roster_keys:
        raise RuntimeError("person aggregation did not preserve the exact opaque roster keys")
    person, dictionary, ledger, diagnostic_payload = apply_qc_and_scales(person, registry)
    component_columns = mapping["component"].tolist()
    zero_usable = daily[component_columns + ["daily_mean_mims", "intensity_gradient", "M60"]].isna().all(axis=1)
    zero_keys = daily.loc[zero_usable, KEY_COLUMNS].drop_duplicates()
    day_raw_columns = [f"{component}_raw" for component in component_columns if component.startswith("DAY_")]
    affected = person.merge(zero_keys.assign(_zero_usable=True), on=KEY_COLUMNS, how="left")
    affected_rows = affected["_zero_usable"].fillna(False).astype(bool)
    if not affected.loc[affected_rows, day_raw_columns].isna().all(axis=None):
        raise RuntimeError("strict required-day missingness was lost for a zero-usable-day participant")
    output_paths = {
        "person": output_dir / "candidate_features.parquet",
        "dictionary": output_dir / "candidate_feature_dictionary.csv",
        "ledger": output_dir / "candidate_exclusion_ledger.csv",
        "qc": output_dir / "candidate_feature_qc.json",
    }
    collisions = [path for path in output_paths.values() if path.exists()]
    if collisions and not overwrite:
        raise FileExistsError(f"refusing to overwrite existing Task 5 outputs: {[str(path) for path in collisions]}")
    output_dir.mkdir(parents=True, exist_ok=True)
    person.to_parquet(output_paths["person"], index=False, compression="zstd")
    _write_csv(dictionary, output_paths["dictionary"])
    _write_csv(ledger, output_paths["ledger"])
    eligible = ledger["status"].eq("ELIGIBLE")
    qc = {
        "status": "pass",
        "outcome_blind": True,
        "registry_version": registry.get("registry_version"),
        "person_row_count": int(len(person)),
        "person_key_unique": bool(not person.duplicated(KEY_COLUMNS).any()),
        "person_key_exact_roster": True,
        "required_day_row_count": int(len(daily)),
        "candidate_unit_count": int(len(ledger)),
        "registered_component_count": int(len(dictionary)),
        "eligible_candidate_count": int(eligible.sum()),
        "excluded_candidate_count": int((~eligible).sum()),
        "eligible_component_count": int(dictionary.loc[dictionary["status"].eq("ELIGIBLE"), "component"].nunique()),
        "zero_usable_day_count": int(zero_usable.sum()),
        "zero_usable_affected_person_count": int(len(zero_keys)),
        "strict_day_missing_propagation_pass": True,
        "standardization": registry.get("standardization"),
        "thresholds": json.loads((ROOT / "results" / "stage6" / "feature_population_thresholds.json").read_text()),
        "qc_thresholds": {
            "pooled_coverage_minimum": POOLED_COVERAGE_MINIMUM,
            "cycle_coverage_minimum": CYCLE_COVERAGE_MINIMUM,
            "cycle_unique_minimum": CYCLE_UNIQUE_MINIMUM,
            "weighted_sd_relative_minimum": VARIANCE_RELATIVE_MINIMUM,
            "baseline_r2_maximum_exclusive": BASELINE_R2_MAXIMUM,
            "deterministic_numeric_tolerance": REPRODUCIBILITY_TOLERANCE,
        },
        "candidate_status_counts": {str(key): int(value) for key, value in ledger["status"].value_counts().sort_index().items()},
        "candidate_reason_counts": {str(key): int(value) for key, value in ledger["reason"].value_counts().sort_index().items()},
        "component_diagnostics": diagnostic_payload["components"],
        "candidate_correlation_condition_diagnostics": diagnostic_payload["correlation_condition"],
        "joint_added_df": 0,
        "joint_added_df_checkpoint_triggered": False,
        "F1_checkpoint_requires_independent_review": True,
        "diagnostic_checkpoint_recorded": bool(diagnostic_payload["correlation_condition"]["diagnostic_triggered"]),
        "output_columns": list(person.columns),
        "output_missing_counts": {column: int(value) for column, value in person.isna().sum().items()},
    }
    output_paths["qc"].write_text(json.dumps(json_safe(qc), indent=2, sort_keys=True, allow_nan=False) + "\n")
    return {
        "status": "pass",
        "rows": len(person),
        "candidate_units": len(ledger),
        "components": len(dictionary),
        "eligible": int(eligible.sum()),
        "excluded": int((~eligible).sum()),
        "output_dir": str(output_dir),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-dir", type=Path, default=ROOT / "results" / "stage6")
    parser.add_argument("--overwrite", action="store_true")
    parser.add_argument("--compare-runs", nargs=2, type=Path, metavar=("RUN_A", "RUN_B"))
    args = parser.parse_args()
    if args.compare_runs:
        print(json.dumps(compare_output_directories(*args.compare_runs), sort_keys=True))
        return
    print(json.dumps(build(args.output_dir, overwrite=args.overwrite), sort_keys=True))


if __name__ == "__main__":
    main()
