#!/usr/bin/env python3
"""Build outcome-isolated Quantity and Intensity features from valid wake minutes."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq


ROOT = Path("@HISTORY_STAGE@")
OUT = ROOT / "results/stage2"


def mx_metric(values: np.ndarray, minutes: int) -> float:
    finite = np.asarray(values, dtype=float)
    finite = finite[np.isfinite(finite)]
    if finite.size < minutes or minutes <= 0:
        return float("nan")
    ordered = np.sort(finite)[::-1]
    return float(ordered[minutes - 1])


def equal_day_quantity(frame: pd.DataFrame, day_col: str, value_col: str) -> dict[str, float]:
    daily = frame.groupby(day_col)[value_col].agg(["mean", "sum"])
    return {
        "mean_mims": float(daily["mean"].mean()),
        "daily_total_mims": float(daily["sum"].mean()),
    }


def strict_daily_mean(values: pd.Series) -> float:
    numeric = pd.to_numeric(values, errors="coerce")
    if numeric.isna().any() or numeric.empty:
        return float("nan")
    return float(numeric.mean())


def intensity_gradient(
    values: np.ndarray, valid: np.ndarray, thresholds: np.ndarray
) -> float:
    values = np.asarray(values, dtype=float)
    valid = np.asarray(valid, dtype=bool)
    thresholds = np.asarray(thresholds, dtype=float)
    values = values[valid & np.isfinite(values) & (values > 0)]
    thresholds = thresholds[np.isfinite(thresholds) & (thresholds > 0)]
    if values.size < 4 or thresholds.size < 3:
        return float("nan")
    cumulative = np.array([(values >= threshold).sum() for threshold in thresholds], dtype=float)
    keep = cumulative > 0
    if keep.sum() < 3:
        return float("nan")
    slope = np.polyfit(np.log(thresholds[keep]), np.log(cumulative[keep]), 1)[0]
    return float(slope)


def weighted_quantile_from_histogram(
    edges: np.ndarray, weighted_counts: np.ndarray, probability: float
) -> float:
    cumulative = np.cumsum(weighted_counts)
    if cumulative[-1] <= 0:
        raise ValueError("empty weighted histogram")
    target = probability * cumulative[-1]
    index = int(np.searchsorted(cumulative, target, side="left"))
    index = min(index, len(edges) - 2)
    before = cumulative[index - 1] if index > 0 else 0.0
    within = weighted_counts[index]
    fraction = 0.0 if within <= 0 else float((target - before) / within)
    lo, hi = edges[index], edges[index + 1]
    if lo > 0 and hi > 0:
        return float(np.exp(np.log(lo) + fraction * (np.log(hi) - np.log(lo))))
    return float(lo + fraction * (hi - lo))


def weighted_correlation(x: pd.Series, y: pd.Series, weights: pd.Series) -> float:
    keep = np.isfinite(x) & np.isfinite(y) & np.isfinite(weights) & (weights > 0)
    xv = np.asarray(x[keep], dtype=float)
    yv = np.asarray(y[keep], dtype=float)
    wv = np.asarray(weights[keep], dtype=float)
    wv = wv / wv.sum()
    x_centered = xv - np.sum(wv * xv)
    y_centered = yv - np.sum(wv * yv)
    denominator = np.sqrt(np.sum(wv * x_centered**2) * np.sum(wv * y_centered**2))
    return float(np.sum(wv * x_centered * y_centered) / denominator)


def left_join_roster(roster: pd.DataFrame, observed: pd.DataFrame) -> pd.DataFrame:
    base = roster.copy()
    duplicate = [column for column in observed.columns if column in base.columns]
    duplicate = [column for column in duplicate if column not in {"cycle", "SEQN"}]
    observed_unique = observed.drop(columns=duplicate)
    return base.merge(
        observed_unique,
        on=["cycle", "SEQN"],
        how="left",
        validate="one_to_one",
    )


def read_valid_day_counts(path: str, roster: pd.DataFrame) -> tuple[set[str], dict[str, int]]:
    table = pq.read_table(
        path,
        columns=["cycle", "SEQN", "day_calculated", "bin_valid_primary"],
    ).to_pandas()
    allowed = set(roster["cycle"].astype(str) + ":" + roster["SEQN"].astype(str))
    table["person"] = table["cycle"].astype(str) + ":" + table["SEQN"].astype(str)
    table = table.loc[
        table["person"].isin(allowed) & table["bin_valid_primary"].fillna(False)
    ]
    table["day_key"] = table["person"] + ":" + table["day_calculated"].astype(str)
    day_keys = set(table["day_key"].unique())
    counts = (
        table[["person", "day_key"]]
        .drop_duplicates()
        .groupby("person")["day_key"]
        .nunique()
        .astype(int)
        .to_dict()
    )
    return day_keys, counts


def iterate_filtered_batches(
    path: str,
    allowed_people: set[str],
    valid_day_keys: set[str],
    columns: list[str],
):
    parquet = pq.ParquetFile(path)
    for batch in parquet.iter_batches(columns=columns, batch_size=300_000):
        frame = batch.to_pandas()
        frame["person"] = frame["cycle"].astype(str) + ":" + frame["SEQN"].astype(str)
        frame["day_key"] = frame["person"] + ":" + frame["day_calculated"].astype(str)
        keep = (
            frame["person"].isin(allowed_people)
            & frame["day_key"].isin(valid_day_keys)
            & frame["is_wake_valid"].fillna(False)
            & np.isfinite(frame["PAXMTSM"])
            & (frame["PAXMTSM"] >= 0)
        )
        if keep.any():
            yield frame.loc[keep]


def main() -> None:
    paths = json.loads((ROOT / "config/paths.json").read_text())
    roster = pd.read_csv(ROOT / "metadata/stage2_opaque_roster.csv")
    roster["person"] = roster["cycle"].astype(str) + ":" + roster["SEQN"].astype(str)
    allowed_people = set(roster["person"])
    weight_map = roster.set_index("person")["WTMEC4YR"].to_dict()
    valid_day_keys, day_counts = read_valid_day_counts(paths["pax_valid_days"], roster)
    if set(day_counts) != allowed_people or min(day_counts.values()) < 4:
        raise RuntimeError("valid-day roster does not match frozen exposure cohort")

    minute_paths = [paths["pax_minutes_cycle_G"], paths["pax_minutes_cycle_H"]]
    columns = ["cycle", "SEQN", "day_calculated", "PAXMTSM", "is_wake_valid"]

    minimum_positive = float("inf")
    maximum = 0.0
    for path in minute_paths:
        for frame in iterate_filtered_batches(path, allowed_people, valid_day_keys, columns):
            values = frame["PAXMTSM"].to_numpy(dtype=float)
            positive = values[values > 0]
            if positive.size:
                minimum_positive = min(minimum_positive, float(positive.min()))
            maximum = max(maximum, float(values.max()))
    if not np.isfinite(minimum_positive) or maximum <= minimum_positive:
        raise RuntimeError("invalid cohort intensity range")

    positive_edges = np.geomspace(minimum_positive, maximum, 50_000)
    edges = np.concatenate(([0.0], positive_edges))
    histogram = np.zeros(len(edges) - 1, dtype=float)
    for path in minute_paths:
        for frame in iterate_filtered_batches(path, allowed_people, valid_day_keys, columns):
            person_weights = frame["person"].map(weight_map).to_numpy(dtype=float)
            person_days = frame["person"].map(day_counts).to_numpy(dtype=float)
            minute_weights = person_weights / person_days
            histogram += np.histogram(
                frame["PAXMTSM"].to_numpy(dtype=float),
                bins=edges,
                weights=minute_weights,
            )[0]

    tail_threshold = weighted_quantile_from_histogram(edges, histogram, 0.90)
    gradient_low = weighted_quantile_from_histogram(edges, histogram, 0.01)
    gradient_high = weighted_quantile_from_histogram(edges, histogram, 0.995)
    gradient_low = max(gradient_low, minimum_positive)
    gradient_thresholds = np.geomspace(gradient_low, gradient_high, 25)

    feature_parts: list[pd.DataFrame] = []
    distribution_parts: list[pd.DataFrame] = []
    for path in minute_paths:
        frames = list(
            iterate_filtered_batches(path, allowed_people, valid_day_keys, columns)
        )
        minute = pd.concat(frames, ignore_index=True)
        daily_rows: list[dict[str, float | int | str]] = []
        for (person, day_key), day in minute.groupby(["person", "day_key"], sort=True):
            values = day["PAXMTSM"].to_numpy(dtype=float)
            daily_rows.append(
                {
                    "person": person,
                    "day_key": day_key,
                    "daily_mean_mims": float(values.mean()),
                    "daily_total_mims": float(values.sum()),
                    "M30": mx_metric(values, 30),
                    "M60": mx_metric(values, 60),
                    "M120": mx_metric(values, 120),
                    "tail_share": float(np.mean(values >= tail_threshold)),
                    "gradient": intensity_gradient(
                        values,
                        np.ones(values.size, dtype=bool),
                        gradient_thresholds,
                    ),
                }
            )
        daily = pd.DataFrame(daily_rows)
        participant = (
            daily.groupby("person", as_index=False)
            .agg(
                mean_mims=("daily_mean_mims", "mean"),
                daily_total_mims=("daily_total_mims", "mean"),
                intensity_gradient=("gradient", strict_daily_mean),
                M30=("M30", strict_daily_mean),
                M60=("M60", strict_daily_mean),
                M120=("M120", strict_daily_mean),
                high_tail_share=("tail_share", "mean"),
                valid_days=("day_key", "nunique"),
            )
        )
        participant[["cycle", "SEQN"]] = participant["person"].str.split(
            ":", n=1, expand=True
        )
        participant["SEQN"] = participant["SEQN"].astype(int)
        feature_parts.append(participant)
        distribution_parts.append(daily)
        del minute, frames, daily

    observed_features = pd.concat(feature_parts, ignore_index=True).drop(columns="person")
    features = left_join_roster(roster, observed_features).sort_values(["cycle", "SEQN"])
    features["valid_days"] = features["person"].map(day_counts).astype(int)
    if len(features) != 1830 or features.duplicated(["cycle", "SEQN"]).any():
        raise RuntimeError("participant feature contract failed")

    correlation = weighted_correlation(
        features["intensity_gradient"], features["M60"], features["WTMEC4YR"]
    )
    retained_intensity = (
        ["intensity_gradient"]
        if abs(correlation) >= 0.85
        else ["intensity_gradient", "M60"]
    )

    feature_columns = [
        "cycle",
        "SEQN",
        "mean_mims",
        "daily_total_mims",
        "intensity_gradient",
        "M30",
        "M60",
        "M120",
        "high_tail_share",
        "valid_days",
    ]
    OUT.mkdir(parents=True, exist_ok=True)
    features[feature_columns].to_parquet(
        OUT / "quantity_intensity_features.parquet", index=False
    )

    dictionary_rows = [
        ["mean_mims", "Quantity", "primary_retained", "Equal-weight mean of daily valid-wake mean MIMS"],
        ["daily_total_mims", "Quantity", "sensitivity", "Equal-weight mean of daily valid-wake total MIMS"],
        ["intensity_gradient", "Intensity", "primary_retained", "Mean daily log-log slope of cumulative minutes above fixed cohort intensity thresholds"],
        ["M30", "Intensity", "interpretive", "Mean daily minimum MIMS among the most active 30 valid-wake minutes"],
        ["M60", "Intensity", "primary_retained" if "M60" in retained_intensity else "not_retained_redundancy", "Mean daily minimum MIMS among the most active 60 valid-wake minutes"],
        ["M120", "Intensity", "interpretive", "Mean daily minimum MIMS among the most active 120 valid-wake minutes"],
        ["high_tail_share", "Intensity", "interpretive", f"Mean daily fraction of valid-wake minutes at or above frozen weighted P90={tail_threshold:.10g}"],
    ]
    pd.DataFrame(
        dictionary_rows, columns=["variable", "domain", "role", "definition"]
    ).to_csv(OUT / "quantity_intensity_dictionary.csv", index=False)

    qc_plot = features[
        ["cycle", "SEQN", "mean_mims", "intensity_gradient", "M60", "high_tail_share"]
    ].melt(id_vars=["cycle", "SEQN"], var_name="variable", value_name="value")
    qc_plot.to_csv(OUT / "quantity_intensity_plot_data.csv", index=False)

    finite_columns = [
        "mean_mims",
        "daily_total_mims",
        "intensity_gradient",
        "M30",
        "M60",
        "M120",
        "high_tail_share",
    ]
    finite_counts = {column: int(np.isfinite(features[column]).sum()) for column in finite_columns}
    qc = {
        "participant_n": len(features),
        "cycles": sorted(features["cycle"].unique().tolist()),
        "valid_days_min": int(features["valid_days"].min()),
        "valid_days_median": float(features["valid_days"].median()),
        "tail_threshold_weighted_p90": tail_threshold,
        "gradient_threshold_p01": gradient_low,
        "gradient_threshold_p995": gradient_high,
        "gradient_threshold_count": len(gradient_thresholds),
        "intensity_gradient_m60_weighted_correlation": correlation,
        "retained_intensity": retained_intensity,
        "finite_counts": finite_counts,
        "participants_without_valid_wake_minutes": int(
            features["mean_mims"].isna().sum()
        ),
        "minimum_feature_coverage": min(finite_counts.values()) / len(features),
        "source_files": [
            paths["pax_minutes_cycle_G"],
            paths["pax_minutes_cycle_H"],
            paths["pax_valid_days"],
            str(ROOT / "metadata/stage2_opaque_roster.csv"),
        ],
        "outcome_values_accessed": False,
        "all_checks_passed": bool(
            len(features) == 1830
            and features["valid_days"].min() >= 4
            and min(finite_counts.values()) / len(features) >= 0.80
            and np.isfinite(correlation)
            and abs(correlation) <= 1
        ),
    }
    (OUT / "quantity_intensity_qc.json").write_text(json.dumps(qc, indent=2) + "\n")
    if not qc["all_checks_passed"]:
        raise RuntimeError("Quantity/Intensity QC failed")


if __name__ == "__main__":
    main()
