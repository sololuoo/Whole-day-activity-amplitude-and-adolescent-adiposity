"""Build population activity thresholds and daily positive counts without outcome data."""

import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq


ROOT = Path(os.environ.get("NHANES_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
KEY_COLUMNS = ["cycle", "SEQN", "day_calculated"]
MINUTE_COLUMNS = KEY_COLUMNS + ["minute_of_day", "PAXMTSM", "is_wake_valid"]
BATCH_SIZE = 250_000
FORBIDDEN_TOKEN_FRAGMENTS = (
    ("DXD", "TOPF"),
    ("DXD", "TRPF"),
    ("total", "_fat"),
    ("trunk", "_fat"),
    ("B", "MI"),
    ("wa", "ist"),
    ("obe", "sity"),
)
WEIGHT_CONSERVATION_TOLERANCE = 1e-10


def forbidden_tokens():
    return tuple("".join(parts) for parts in FORBIDDEN_TOKEN_FRAGMENTS)


def assert_outcome_isolated_text(source):
    """Reject source text containing any prohibited analysis-field token."""
    for token in forbidden_tokens():
        if token in source:
            raise RuntimeError(f"forbidden token in source: {token}")


def assert_project_source_isolation():
    for relative in ("scripts/14_feature_kernels.py", "scripts/14_build_feature_thresholds.py"):
        assert_outcome_isolated_text((ROOT / relative).read_text())


def minute_weights(days):
    """Split supported participants' weights over positive-contributing days/minutes."""
    required = {"person", "positive_n", "person_weight"}
    missing = required.difference(days.columns)
    if missing:
        raise ValueError(f"missing day-weight columns: {sorted(missing)}")
    positive = days["positive_n"] > 0
    support_days = days.loc[positive].groupby("person", sort=False).size()
    result = []
    for row in days.itertuples(index=False):
        positive_n = int(getattr(row, "positive_n"))
        if positive_n < 0:
            raise ValueError("positive_n must be non-negative")
        if positive_n == 0:
            result.append(np.zeros(0, dtype=float))
            continue
        person = getattr(row, "person")
        weight = float(getattr(row, "person_weight"))
        if not np.isfinite(weight) or weight <= 0:
            raise ValueError("person_weight must be finite and positive")
        result.append(np.full(positive_n, weight / support_days.loc[person] / positive_n))
    return result


def _validate_weighted_values(values, weights):
    value = np.asarray(values, dtype=float).reshape(-1)
    weight = np.asarray(weights, dtype=float).reshape(-1)
    if len(value) != len(weight) or len(value) == 0:
        raise ValueError("values and weights must be non-empty arrays of equal length")
    if not (np.isfinite(value).all() and np.isfinite(weight).all() and (weight > 0).all()):
        raise ValueError("values must be finite and weights must be finite and positive")
    return value, weight


def weighted_quantiles(values, weights, probabilities):
    """Compute exact weighted quantiles from one stable values/weights ordering."""
    value, weight = _validate_weighted_values(values, weights)
    probabilities = tuple(float(probability) for probability in probabilities)
    if not probabilities or any(not 0 < probability <= 1 for probability in probabilities):
        raise ValueError("probabilities must lie in (0, 1]")
    order = np.argsort(value, kind="mergesort")
    ordered_values = value[order]
    cumulative = np.cumsum(weight[order])
    return {
        probability: float(ordered_values[np.searchsorted(cumulative, probability * cumulative[-1], side="left")])
        for probability in probabilities
    }


def weighted_quantile(values, weights, quantile):
    """Return one exact weighted quantile using the common quantile implementation."""
    return weighted_quantiles(values, weights, (quantile,))[float(quantile)]


def assert_monotone_minute_order(
    rows,
    cycle_column="cycle",
    seqn_column="SEQN",
    day_column="day",
    minute_column="clock_minute",
    previous_key=None,
):
    """Raise if chronological minute keys decrease or duplicate; return the last key."""
    columns = [cycle_column, seqn_column, day_column, minute_column]
    missing = set(columns).difference(rows.columns)
    if missing:
        raise ValueError(f"missing minute-order columns: {sorted(missing)}")
    previous = previous_key
    for key in rows.loc[:, columns].itertuples(index=False, name=None):
        normalized = (str(key[0]), int(key[1]), int(key[2]), int(key[3]))
        if previous is not None and normalized <= previous:
            raise RuntimeError(f"minute ordering contract failed at {normalized}")
        previous = normalized
    return previous


def project_paths():
    config = json.loads((ROOT / "config" / "paths.json").read_text())
    return {
        "cycle_G": Path(config["pax_minutes_cycle_G"]),
        "cycle_H": Path(config["pax_minutes_cycle_H"]),
        "valid_days": Path(config["pax_valid_days"]),
        "roster": ROOT / "results" / "stage6" / "feature_discovery_roster.csv",
        "output": ROOT / "results" / "stage6",
    }


def require_columns(path, columns):
    parquet = pq.ParquetFile(path)
    available = set(parquet.schema.names)
    missing = set(columns).difference(available)
    if missing:
        raise ValueError(f"{path} is missing required columns: {sorted(missing)}")
    return parquet


def load_roster(path):
    required = ["cycle", "SEQN", "WTMEC4YR"]
    roster = pd.read_csv(path, usecols=required)
    if roster.duplicated(["cycle", "SEQN"]).any():
        raise RuntimeError("opaque roster contains duplicate participant keys")
    roster["WTMEC4YR"] = pd.to_numeric(roster["WTMEC4YR"], errors="coerce")
    if roster["WTMEC4YR"].isna().any() or (roster["WTMEC4YR"] <= 0).any():
        raise RuntimeError("opaque roster contains invalid four-year weights")
    return roster


def load_eligible_days(path, roster):
    require_columns(path, KEY_COLUMNS)
    days = pd.read_parquet(path, columns=KEY_COLUMNS).drop_duplicates()
    if days.duplicated(KEY_COLUMNS).any():
        raise RuntimeError("primary eligible-day keys are not unique")
    days = days.merge(roster, on=["cycle", "SEQN"], how="inner", validate="many_to_one")
    if days.empty:
        raise RuntimeError("no primary eligible days overlap the frozen exposure cohort")
    return days.sort_values(KEY_COLUMNS, kind="mergesort").reset_index(drop=True)


def iter_minute_batches(paths):
    for label in ("cycle_G", "cycle_H"):
        parquet = require_columns(paths[label], MINUTE_COLUMNS)
        for batch in parquet.iter_batches(batch_size=BATCH_SIZE, columns=MINUTE_COLUMNS):
            yield label, batch.to_pandas()


def audit_source_order(paths):
    previous = None
    per_file = {label: 0 for label in ("cycle_G", "cycle_H")}
    for label, rows in iter_minute_batches(paths):
        previous = assert_monotone_minute_order(
            rows,
            day_column="day_calculated",
            minute_column="minute_of_day",
            previous_key=previous,
        )
        per_file[label] += len(rows)
    return {
        "contract": "strictly increasing (cycle, SEQN, day_calculated, minute_of_day)",
        "duplicate_or_decreasing_keys": 0,
        "files": per_file,
        "rows_audited": int(sum(per_file.values())),
        "status": "pass",
    }


def selected_minutes(rows, eligible_days):
    selected = rows.merge(eligible_days.loc[:, KEY_COLUMNS], on=KEY_COLUMNS, how="inner", validate="many_to_one")
    values = pd.to_numeric(selected["PAXMTSM"], errors="coerce")
    selected["positive"] = selected["is_wake_valid"].astype(bool) & np.isfinite(values) & (values > 0)
    selected["PAXMTSM"] = values
    return selected


def count_positive_minutes(paths, eligible_days):
    pieces = []
    for _, rows in iter_minute_batches(paths):
        positive = selected_minutes(rows, eligible_days)
        positive = positive.loc[positive["positive"], KEY_COLUMNS]
        if not positive.empty:
            pieces.append(positive.groupby(KEY_COLUMNS, sort=False).size().rename("positive_n"))
    if pieces:
        counts = pd.concat(pieces).groupby(level=KEY_COLUMNS, sort=False).sum().reset_index()
    else:
        counts = pd.DataFrame(columns=KEY_COLUMNS + ["positive_n"])
    days = eligible_days.merge(counts, on=KEY_COLUMNS, how="left", validate="one_to_one")
    days["positive_n"] = days["positive_n"].fillna(0).astype("int64")
    if days.duplicated(KEY_COLUMNS).any():
        raise RuntimeError("daily positive-count output has duplicate keys")
    return days.sort_values(KEY_COLUMNS, kind="mergesort").reset_index(drop=True)


def add_minute_weights(days):
    """Allocate each supported participant's full weight across positive-contributing days."""
    weighted = days.copy()
    weighted["person"] = weighted["cycle"].astype(str) + "::" + weighted["SEQN"].astype(str)
    support = weighted["positive_n"] > 0
    support_days = weighted.loc[support].groupby("person", sort=False).size()
    weighted["minute_weight"] = 0.0
    weighted.loc[support, "minute_weight"] = (
        weighted.loc[support, "WTMEC4YR"]
        / weighted.loc[support, "person"].map(support_days)
        / weighted.loc[support, "positive_n"]
    )
    return weighted


def support_weight_metadata(weighted_days):
    """Summarize support inclusion/exclusion and participant-level weight conservation."""
    required = {"person", "WTMEC4YR", "positive_n", "minute_weight"}
    missing = required.difference(weighted_days.columns)
    if missing:
        raise ValueError(f"missing support-weight columns: {sorted(missing)}")
    frame = weighted_days.copy()
    frame["allocated_weight"] = frame["positive_n"] * frame["minute_weight"]
    participant = frame.groupby("person", sort=False).agg(
        person_weight=("WTMEC4YR", "first"),
        allocated_weight=("allocated_weight", "sum"),
        positive_day_count=("positive_n", lambda values: int((values > 0).sum())),
    )
    supported = participant["positive_day_count"] > 0
    errors = (participant.loc[supported, "allocated_weight"] - participant.loc[supported, "person_weight"]).abs()
    all_zero_people = participant.index[~supported]
    zero_day_count = int((frame["positive_n"] == 0).sum())
    all_zero_day_count = int(frame.loc[frame["person"].isin(all_zero_people)].shape[0])
    return {
        "all_zero_eligible_day_count": all_zero_day_count,
        "all_zero_person_count": int((~supported).sum()),
        "eligible_person_count": int(len(participant)),
        "max_abs_weight_conservation_error": float(errors.max()) if len(errors) else 0.0,
        "positive_contributing_day_count": int(supported.sum() and frame.loc[frame["positive_n"] > 0].shape[0]),
        "supported_person_count": int(supported.sum()),
        "weight_conservation_tolerance": WEIGHT_CONSERVATION_TOLERANCE,
        "weight_conservation_pass": bool((errors <= WEIGHT_CONSERVATION_TOLERANCE).all()),
        "zero_positive_eligible_day_count": zero_day_count,
    }


def collect_weighted_positive_values(paths, weighted_days):
    day_weights = weighted_days.loc[weighted_days["positive_n"] > 0, KEY_COLUMNS + ["minute_weight"]]
    values = []
    weights = []
    for _, rows in iter_minute_batches(paths):
        positive = selected_minutes(rows, day_weights)
        positive = positive.loc[positive["positive"], ["PAXMTSM"] + KEY_COLUMNS]
        positive = positive.merge(day_weights, on=KEY_COLUMNS, how="left", validate="many_to_one")
        if positive["minute_weight"].isna().any():
            raise RuntimeError("positive minute has no participant/day-split weight")
        if not positive.empty:
            values.append(positive["PAXMTSM"].to_numpy(dtype=float))
            weights.append(positive["minute_weight"].to_numpy(dtype=float))
    if not values:
        raise RuntimeError("frozen exposure cohort has no positive valid minutes")
    return np.concatenate(values), np.concatenate(weights)


def write_json(path, payload):
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")


def main():
    assert_project_source_isolation()
    paths = project_paths()
    roster = load_roster(paths["roster"])
    eligible_days = load_eligible_days(paths["valid_days"], roster)
    order_audit = audit_source_order(paths)
    counted_days = count_positive_minutes(paths, eligible_days)
    if not counted_days.loc[:, KEY_COLUMNS].equals(eligible_days.loc[:, KEY_COLUMNS]):
        raise RuntimeError("daily positive-count keys do not exactly match frozen primary eligible-day keys")
    weighted_days = add_minute_weights(counted_days)
    support_metadata = support_weight_metadata(weighted_days)
    if not support_metadata["weight_conservation_pass"]:
        raise RuntimeError("participant support-weight conservation failed")
    values, weights = collect_weighted_positive_values(paths, weighted_days)
    quantiles = weighted_quantiles(values, weights, (0.75, 0.90))
    threshold_75 = quantiles[0.75]
    threshold_90 = quantiles[0.90]
    if not (np.isfinite(threshold_75) and np.isfinite(threshold_90) and threshold_75 < threshold_90):
        raise RuntimeError("threshold validation failed: require finite T75 < T90")
    output = paths["output"]
    output.mkdir(parents=True, exist_ok=True)
    counted_days.loc[:, KEY_COLUMNS + ["positive_n"]].to_parquet(output / "day_positive_minute_counts.parquet", index=False)
    thresholds = {
        "T75": threshold_75,
        "T90": threshold_90,
        "eligible_day_count": int(len(counted_days)),
        "eligible_person_count": int(counted_days[["cycle", "SEQN"]].drop_duplicates().shape[0]),
        "positive_minute_count": int(len(values)),
        "quantile_method": "exact first value with cumulative participant/day/minute-split weight at or above quantile",
        "standardization": "pooled frozen exposure cohort; four-year MEC weights; outcome-blind",
        "weight_support": support_metadata,
        "weighting": "supported participant weight divided equally over positive-contributing eligible days, then positive valid minutes within day",
    }
    order_audit["weight_support"] = support_metadata
    write_json(output / "feature_population_thresholds.json", thresholds)
    write_json(output / "minute_order_audit.json", order_audit)
    print(json.dumps({"T75": threshold_75, "T90": threshold_90, "eligible_days": len(counted_days), "positive_minutes": len(values), "weight_support": support_metadata}, sort_keys=True))


if __name__ == "__main__":
    main()
