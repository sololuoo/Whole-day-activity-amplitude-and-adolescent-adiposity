#!/usr/bin/env python3
"""Build outcome-blind Intensity robustness features for all registered definitions."""

from __future__ import annotations

from collections import defaultdict
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq


ROOT = Path("@HISTORY_STAGE@")
OUT = ROOT / "results/stage5"


def mx_metric(values: np.ndarray, minutes: int) -> float:
    x = np.asarray(values, dtype=float)
    x = x[np.isfinite(x)]
    if minutes <= 0 or x.size < minutes:
        return float("nan")
    return float(np.partition(x, x.size - minutes)[x.size - minutes])


def intensity_gradient(values: np.ndarray, thresholds: np.ndarray) -> float:
    x = np.asarray(values, dtype=float)
    x = x[np.isfinite(x) & (x > 0)]
    thresholds = np.asarray(thresholds, dtype=float)
    thresholds = thresholds[np.isfinite(thresholds) & (thresholds > 0)]
    if x.size < 4 or thresholds.size < 3:
        return float("nan")
    cumulative = np.array([(x >= threshold).sum() for threshold in thresholds], dtype=float)
    keep = cumulative > 0
    if keep.sum() < 3:
        return float("nan")
    return float(np.polyfit(np.log(thresholds[keep]), np.log(cumulative[keep]), 1)[0])


def daily_metric_bundle(values: np.ndarray, thresholds: np.ndarray, tail_threshold: float) -> dict[str, float]:
    x = np.asarray(values, dtype=float)
    x = x[np.isfinite(x) & (x >= 0)]
    if x.size == 0:
        return {name: float("nan") for name in ["daily_mean_mims", "M30", "M60", "M120", "high_tail_share", "intensity_gradient"]}
    return {
        "daily_mean_mims": float(x.mean()),
        "M30": mx_metric(x, 30),
        "M60": mx_metric(x, 60),
        "M120": mx_metric(x, 120),
        "high_tail_share": float(np.mean(x >= tail_threshold)),
        "intensity_gradient": intensity_gradient(x, thresholds),
    }


def strict_equal_day_mean(values: pd.Series) -> float:
    x = pd.to_numeric(values, errors="coerce")
    if x.empty or x.isna().any():
        return float("nan")
    return float(x.mean())


def eligible_day_keys(
    days: pd.DataFrame,
    valid_day_minutes: int,
    minimum_valid_days: int,
    exclude_transition: bool,
) -> tuple[set[str], dict[str, int]]:
    column = "transition_valid_minutes" if exclude_transition else "valid_minutes"
    valid = days.loc[days[column] >= valid_day_minutes, ["person", "day_key"]].drop_duplicates()
    counts = valid.groupby("person")["day_key"].nunique().astype(int)
    counts = counts.loc[counts >= minimum_valid_days]
    keep_people = set(counts.index)
    valid = valid.loc[valid["person"].isin(keep_people)]
    return set(valid["day_key"]), counts.to_dict()


def accelerometer_scenario_specs(contract: dict) -> dict[str, dict]:
    source = contract["accelerometer_scenarios"]
    return {
        "primary_raw_quantity": source["primary"],
        "valid_day_18h": source["valid_day_18h"],
        "minimum_days_3": source["minimum_days_3"],
        "minimum_days_5": source["minimum_days_5"],
        "exclude_transition": source["exclude_transition"],
    }


def weighted_quantile_from_histogram(edges: np.ndarray, counts: np.ndarray, probability: float) -> float:
    cumulative = np.cumsum(counts)
    if cumulative.size == 0 or cumulative[-1] <= 0:
        raise RuntimeError("weighted histogram is empty")
    target = probability * cumulative[-1]
    index = min(int(np.searchsorted(cumulative, target, side="left")), len(edges) - 2)
    before = cumulative[index - 1] if index else 0.0
    fraction = 0.0 if counts[index] <= 0 else float((target - before) / counts[index])
    low, high = float(edges[index]), float(edges[index + 1])
    if low > 0 and high > 0:
        return float(np.exp(np.log(low) + fraction * (np.log(high) - np.log(low))))
    return low + fraction * (high - low)


def iterate_batches(path: str, columns: list[str]):
    parquet = pq.ParquetFile(path)
    yield from parquet.iter_batches(columns=columns, batch_size=300_000)


def add_keys(frame: pd.DataFrame) -> pd.DataFrame:
    frame["person"] = frame["cycle"].astype(str) + ":" + frame["SEQN"].astype(str)
    frame["day_key"] = frame["person"] + ":" + frame["day_calculated"].astype(str)
    return frame


def scan_day_validity(paths: list[str], allowed_people: set[str]) -> tuple[pd.DataFrame, float, float]:
    parts: list[pd.DataFrame] = []
    minimum_positive = float("inf")
    maximum = 0.0
    columns = ["cycle", "SEQN", "day_calculated", "PAXMTSM", "is_valid_minute", "is_wake_valid", "is_transition"]
    for path in paths:
        for batch in iterate_batches(path, columns):
            frame = add_keys(batch.to_pandas())
            frame = frame.loc[frame["person"].isin(allowed_people)]
            if frame.empty:
                continue
            valid = frame["is_valid_minute"].fillna(False).to_numpy(bool)
            transition = frame["is_transition"].fillna(False).to_numpy(bool)
            frame["valid_count"] = valid.astype(np.int16)
            frame["transition_valid_count"] = (valid & ~transition).astype(np.int16)
            parts.append(
                frame.groupby(["person", "day_key"], as_index=False, sort=False).agg(
                    valid_minutes=("valid_count", "sum"),
                    transition_valid_minutes=("transition_valid_count", "sum"),
                )
            )
            wake = frame["is_wake_valid"].fillna(False).to_numpy(bool)
            values = pd.to_numeric(frame["PAXMTSM"], errors="coerce").to_numpy(float)
            positive = values[wake & np.isfinite(values) & (values > 0)]
            if positive.size:
                minimum_positive = min(minimum_positive, float(positive.min()))
                maximum = max(maximum, float(positive.max()))
    days = pd.concat(parts, ignore_index=True).groupby(["person", "day_key"], as_index=False).agg(
        valid_minutes=("valid_minutes", "sum"),
        transition_valid_minutes=("transition_valid_minutes", "sum"),
    )
    if not np.isfinite(minimum_positive) or maximum <= minimum_positive:
        raise RuntimeError("invalid valid-wake intensity range")
    return days, minimum_positive, maximum


def frozen_primary_days(path: str, allowed_people: set[str]) -> tuple[set[str], dict[str, int]]:
    frame = pq.read_table(path, columns=["cycle", "SEQN", "day_calculated", "bin_valid_primary"]).to_pandas()
    frame = add_keys(frame)
    valid = frame.loc[frame["person"].isin(allowed_people) & frame["bin_valid_primary"].fillna(False), ["person", "day_key"]].drop_duplicates()
    counts = valid.groupby("person")["day_key"].nunique().astype(int)
    counts = counts.loc[counts >= 4]
    valid = valid.loc[valid["person"].isin(set(counts.index))]
    return set(valid["day_key"]), counts.to_dict()


def build_histograms(
    minute_paths: list[str],
    roster: pd.DataFrame,
    scenario_days: dict[str, set[str]],
    scenario_counts: dict[str, dict[str, int]],
    edges: np.ndarray,
) -> dict[str, np.ndarray]:
    allowed_people = set(roster["person"])
    weight_map = roster.set_index("person")["WTMEC4YR"].to_dict()
    histograms = {name: np.zeros(len(edges) - 1, dtype=float) for name in scenario_days}
    columns = ["cycle", "SEQN", "day_calculated", "PAXMTSM", "is_wake_valid", "is_transition"]
    for path in minute_paths:
        for batch in iterate_batches(path, columns):
            frame = add_keys(batch.to_pandas())
            frame = frame.loc[frame["person"].isin(allowed_people)]
            if frame.empty:
                continue
            values = pd.to_numeric(frame["PAXMTSM"], errors="coerce").to_numpy(float)
            base = frame["is_wake_valid"].fillna(False).to_numpy(bool) & np.isfinite(values) & (values >= 0)
            transition = frame["is_transition"].fillna(False).to_numpy(bool)
            for name, day_keys in scenario_days.items():
                mask = base & frame["day_key"].isin(day_keys).to_numpy()
                if name == "exclude_transition":
                    mask &= ~transition
                if not mask.any():
                    continue
                people = frame.loc[mask, "person"]
                weights = people.map(weight_map).to_numpy(float) / people.map(scenario_counts[name]).to_numpy(float)
                histograms[name] += np.histogram(values[mask], bins=edges, weights=weights)[0]
    return histograms


def collect_cycle_values(
    path: str,
    allowed_people: set[str],
    standard_days: set[str],
    transition_days: set[str],
) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray]]:
    standard_parts: dict[str, list[np.ndarray]] = defaultdict(list)
    transition_parts: dict[str, list[np.ndarray]] = defaultdict(list)
    columns = ["cycle", "SEQN", "day_calculated", "PAXMTSM", "is_wake_valid", "is_transition"]
    for batch in iterate_batches(path, columns):
        frame = add_keys(batch.to_pandas())
        frame = frame.loc[frame["person"].isin(allowed_people)]
        if frame.empty:
            continue
        values = pd.to_numeric(frame["PAXMTSM"], errors="coerce").to_numpy(float)
        wake = frame["is_wake_valid"].fillna(False).to_numpy(bool) & np.isfinite(values) & (values >= 0)
        transition = frame["is_transition"].fillna(False).to_numpy(bool)
        use_standard = frame.loc[wake & frame["day_key"].isin(standard_days).to_numpy(), ["day_key", "PAXMTSM"]]
        for key, group in use_standard.groupby("day_key", sort=False):
            standard_parts[key].append(group["PAXMTSM"].to_numpy(float))
        use_transition = frame.loc[wake & ~transition & frame["day_key"].isin(transition_days).to_numpy(), ["day_key", "PAXMTSM"]]
        for key, group in use_transition.groupby("day_key", sort=False):
            transition_parts[key].append(group["PAXMTSM"].to_numpy(float))
    standard = {key: np.concatenate(parts) for key, parts in standard_parts.items()}
    transition_values = {key: np.concatenate(parts) for key, parts in transition_parts.items()}
    return standard, transition_values


def aggregate_participants(daily: pd.DataFrame) -> pd.DataFrame:
    metric_columns = [column for column in daily.columns if column not in {"person", "day_key"}]
    aggregations = {column: strict_equal_day_mean for column in metric_columns}
    participant = daily.groupby("person", as_index=False).agg(aggregations)
    if "daily_mean_mims" in participant.columns:
        participant = participant.rename(columns={"daily_mean_mims": "mean_mims"})
    participant["valid_days"] = daily.groupby("person")["day_key"].nunique().reindex(participant["person"]).to_numpy(int)
    participant[["cycle", "SEQN"]] = participant["person"].str.split(":", n=1, expand=True)
    participant["SEQN"] = participant["SEQN"].astype(int)
    return participant


def complete_participant_roster(participant: pd.DataFrame, expected_counts: dict[str, int]) -> pd.DataFrame:
    expected = pd.DataFrame({"person": list(expected_counts), "expected_valid_days": list(expected_counts.values())})
    observed = participant.drop(columns=["cycle", "SEQN", "valid_days"], errors="ignore")
    completed = expected.merge(observed, on="person", how="left", validate="one_to_one")
    completed["valid_days"] = completed.pop("expected_valid_days").astype(int)
    completed[["cycle", "SEQN"]] = completed["person"].str.split(":", n=1, expand=True)
    completed["SEQN"] = completed["SEQN"].astype(int)
    return completed


def make_model_feature_rows(participants: dict[str, pd.DataFrame]) -> pd.DataFrame:
    primary = participants["primary_raw_quantity"].copy()
    definitions = {
        "primary_raw_quantity": ("mean_mims", "intensity_gradient", "M60"),
        "log1p_quantity": ("mean_mims", "intensity_gradient", "M60"),
        "gradient_lower_p005": ("mean_mims", "gradient_lower_p005", "M60"),
        "gradient_lower_p020": ("mean_mims", "gradient_lower_p020", "M60"),
        "gradient_upper_p990": ("mean_mims", "gradient_upper_p990", "M60"),
        "gradient_upper_p999": ("mean_mims", "gradient_upper_p999", "M60"),
        "gradient_grid_15": ("mean_mims", "gradient_grid_15", "M60"),
        "gradient_grid_35": ("mean_mims", "gradient_grid_35", "M60"),
        "replace_m60_m30": ("mean_mims", "intensity_gradient", "M30"),
        "replace_m60_m120": ("mean_mims", "intensity_gradient", "M120"),
        "replace_m60_tail_share": ("mean_mims", "intensity_gradient", "high_tail_share"),
    }
    rows: list[pd.DataFrame] = []
    for scenario, (quantity, first, second) in definitions.items():
        frame = primary[["cycle", "SEQN", "valid_days", quantity, first, second]].copy()
        frame.columns = ["cycle", "SEQN", "valid_days", "quantity", "intensity_1", "intensity_2"]
        frame["scenario"] = scenario
        frame["quantity_transform"] = "log1p" if scenario == "log1p_quantity" else "identity"
        frame["intensity_1_source"] = first
        frame["intensity_2_source"] = second
        rows.append(frame)
    for scenario in ["valid_day_18h", "minimum_days_3", "minimum_days_5", "exclude_transition"]:
        source = participants[scenario]
        frame = source[["cycle", "SEQN", "valid_days", "mean_mims", "intensity_gradient", "M60"]].copy()
        frame.columns = ["cycle", "SEQN", "valid_days", "quantity", "intensity_1", "intensity_2"]
        frame["scenario"] = scenario
        frame["quantity_transform"] = "identity"
        frame["intensity_1_source"] = "intensity_gradient"
        frame["intensity_2_source"] = "M60"
        rows.append(frame)
    return pd.concat(rows, ignore_index=True)[["scenario", "cycle", "SEQN", "valid_days", "quantity", "quantity_transform", "intensity_1", "intensity_1_source", "intensity_2", "intensity_2_source"]]


def reproduction_errors(frozen: pd.DataFrame, rebuilt: pd.DataFrame, mapping: dict[str, str]) -> dict[str, float]:
    comparison = frozen.merge(rebuilt, on=["cycle", "SEQN"], suffixes=("_frozen", "_rebuilt"), validate="one_to_one")
    errors: dict[str, float] = {}
    overlapping = (set(frozen.columns) & set(rebuilt.columns)) - {"cycle", "SEQN"}
    for frozen_name, rebuilt_name in mapping.items():
        frozen_column = f"{frozen_name}_frozen" if frozen_name in overlapping else frozen_name
        rebuilt_column = f"{rebuilt_name}_rebuilt" if rebuilt_name in overlapping else rebuilt_name
        frozen_values = comparison[frozen_column]
        rebuilt_values = comparison[rebuilt_column]
        if not np.array_equal(frozen_values.isna().to_numpy(), rebuilt_values.isna().to_numpy()):
            raise RuntimeError(f"primary positive-control missingness differs for {frozen_name}")
        difference = np.abs(frozen_values.to_numpy(float) - rebuilt_values.to_numpy(float))
        errors[frozen_name] = float(np.nanmax(difference)) if np.isfinite(difference).any() else 0.0
    return errors


def main() -> None:
    contract = json.loads((ROOT / "config/stage5_intensity_robustness_contract.json").read_text())
    paths = json.loads((ROOT / "config/paths.json").read_text())
    roster = pd.read_csv(ROOT / "metadata/stage5_opaque_age_roster.csv")
    if len(roster) != 2636 or roster.duplicated(["cycle", "SEQN"]).any():
        raise RuntimeError("stage5 opaque age roster contract failed")
    roster["person"] = roster["cycle"].astype(str) + ":" + roster["SEQN"].astype(str)
    allowed_people = set(roster["person"])
    minute_paths = [paths["pax_minutes_cycle_G"], paths["pax_minutes_cycle_H"]]

    days, minimum_positive, maximum = scan_day_validity(minute_paths, allowed_people)
    raw_scenario_days: dict[str, set[str]] = {}
    raw_scenario_counts: dict[str, dict[str, int]] = {}
    for name, spec in accelerometer_scenario_specs(contract).items():
        keys, counts = eligible_day_keys(days, int(spec["valid_day_minutes"]), int(spec["minimum_valid_days"]), bool(spec["exclude_transition"]))
        raw_scenario_days[name] = keys
        raw_scenario_counts[name] = counts

    frozen_keys, frozen_counts = frozen_primary_days(paths["pax_valid_days"], allowed_people)
    raw_primary_key_match = frozen_keys == raw_scenario_days["primary_raw_quantity"]
    raw_scenario_days["primary_raw_quantity"] = frozen_keys
    raw_scenario_counts["primary_raw_quantity"] = frozen_counts
    five_people = {person for person, count in frozen_counts.items() if count >= 5}
    raw_scenario_days["minimum_days_5"] = {key for key in frozen_keys if key.rsplit(":", 1)[0] in five_people}
    raw_scenario_counts["minimum_days_5"] = {person: frozen_counts[person] for person in five_people}

    edges = np.concatenate(([0.0], np.geomspace(minimum_positive, maximum, 50_000)))
    histograms = build_histograms(minute_paths, roster, raw_scenario_days, raw_scenario_counts, edges)
    thresholds: dict[str, dict[str, object]] = {}
    for name, histogram in histograms.items():
        low = max(weighted_quantile_from_histogram(edges, histogram, 0.01), minimum_positive)
        high = weighted_quantile_from_histogram(edges, histogram, 0.995)
        thresholds[name] = {
            "low": low,
            "high": high,
            "tail": weighted_quantile_from_histogram(edges, histogram, 0.90),
            "grid": np.geomspace(low, high, 25),
        }
    primary_hist = histograms["primary_raw_quantity"]
    primary_thresholds = thresholds["primary_raw_quantity"]
    variants = {
        "gradient_lower_p005": np.geomspace(max(weighted_quantile_from_histogram(edges, primary_hist, 0.005), minimum_positive), primary_thresholds["high"], 25),
        "gradient_lower_p020": np.geomspace(max(weighted_quantile_from_histogram(edges, primary_hist, 0.02), minimum_positive), primary_thresholds["high"], 25),
        "gradient_upper_p990": np.geomspace(primary_thresholds["low"], weighted_quantile_from_histogram(edges, primary_hist, 0.99), 25),
        "gradient_upper_p999": np.geomspace(primary_thresholds["low"], weighted_quantile_from_histogram(edges, primary_hist, 0.999), 25),
        "gradient_grid_15": np.geomspace(primary_thresholds["low"], primary_thresholds["high"], 15),
        "gradient_grid_35": np.geomspace(primary_thresholds["low"], primary_thresholds["high"], 35),
    }

    daily_rows: dict[str, list[dict[str, object]]] = {name: [] for name in raw_scenario_days}
    standard_union = set().union(*(keys for name, keys in raw_scenario_days.items() if name != "exclude_transition"))
    transition_days = raw_scenario_days["exclude_transition"]
    for path in minute_paths:
        standard_values, transition_values = collect_cycle_values(path, allowed_people, standard_union, transition_days)
        for name, day_keys in raw_scenario_days.items():
            source = transition_values if name == "exclude_transition" else standard_values
            spec_thresholds = thresholds[name]
            for day_key in sorted(key for key in day_keys if key in source):
                person = day_key.rsplit(":", 1)[0]
                metrics = daily_metric_bundle(source[day_key], spec_thresholds["grid"], float(spec_thresholds["tail"]))
                row: dict[str, object] = {"person": person, "day_key": day_key, **metrics}
                if name == "primary_raw_quantity":
                    for variant_name, grid in variants.items():
                        row[variant_name] = intensity_gradient(source[day_key], grid)
                daily_rows[name].append(row)

    participants: dict[str, pd.DataFrame] = {}
    for name, rows in daily_rows.items():
        daily = pd.DataFrame(rows)
        if daily.empty:
            raise RuntimeError(f"no daily metrics for {name}")
        participants[name] = complete_participant_roster(aggregate_participants(daily), raw_scenario_counts[name])
        expected_people = set(raw_scenario_counts[name])
        observed_people = set(participants[name]["person"])
        if observed_people != expected_people:
            raise RuntimeError(f"participant mismatch for {name}: expected {len(expected_people)}, observed {len(observed_people)}")
        if name == "primary_raw_quantity":
            OUT.mkdir(parents=True, exist_ok=True)
            daily.to_parquet(OUT / "primary_daily_intensity_cache.parquet", index=False)

    frozen = pd.read_parquet(ROOT / "results/stage2/quantity_intensity_features.parquet").sort_values(["cycle", "SEQN"])
    rebuilt = participants["primary_raw_quantity"].sort_values(["cycle", "SEQN"])
    if set(map(tuple, frozen[["cycle", "SEQN"]].itertuples(index=False, name=None))) != set(map(tuple, rebuilt[["cycle", "SEQN"]].itertuples(index=False, name=None))):
        raise RuntimeError("primary feature participant keys do not reproduce Stage 2")
    mapping = {"mean_mims": "mean_mims", "intensity_gradient": "intensity_gradient", "M30": "M30", "M60": "M60", "M120": "M120", "high_tail_share": "high_tail_share"}
    errors = reproduction_errors(frozen, rebuilt, mapping)
    if max(errors.values()) > 1e-10:
        raise RuntimeError(f"primary positive-control reproduction failed: {errors}")

    model_features = make_model_feature_rows(participants)
    if model_features.duplicated(["scenario", "cycle", "SEQN"]).any():
        raise RuntimeError("model-feature keys are not unique")
    OUT.mkdir(parents=True, exist_ok=True)
    model_features.to_parquet(OUT / "intensity_sensitivity_features.parquet", index=False)
    pd.DataFrame(
        [{"scenario": name, "participants": len(frame), "valid_days_min": int(frame["valid_days"].min()), "valid_days_median": float(frame["valid_days"].median())} for name, frame in participants.items()]
    ).to_csv(OUT / "intensity_sensitivity_feature_flow.csv", index=False)
    qc = {
        "status": "PASS",
        "outcome_fields_read": False,
        "age_roster_n": len(roster),
        "raw_primary_day_keys_match_frozen": raw_primary_key_match,
        "primary_reproduction_max_absolute_errors": errors,
        "scenario_participant_counts": {name: len(frame) for name, frame in participants.items()},
        "thresholds": {name: {"lower": float(value["low"]), "upper": float(value["high"]), "tail_p90": float(value["tail"])} for name, value in thresholds.items()},
        "model_feature_rows": len(model_features),
    }
    (OUT / "intensity_sensitivity_feature_qc.json").write_text(json.dumps(qc, indent=2) + "\n")
    print(json.dumps(qc, indent=2))


if __name__ == "__main__":
    main()
