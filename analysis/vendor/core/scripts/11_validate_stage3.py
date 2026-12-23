#!/usr/bin/env python3
"""Independent reviewer-style validation of the formal 288-point curves."""
from __future__ import annotations
import json, pathlib, sys
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

root = pathlib.Path(sys.argv[1]).resolve()
src = root / "data_derived" / "curve_stage3"
res = root / "results" / "qc"
res.mkdir(parents=True, exist_ok=True)

with open(src / "stage3_processing_report.json", encoding="utf-8") as f:
    report = json.load(f)
qc = pd.read_csv(src / "pax_person_curve_qc.csv")
curves = pq.read_table(src / "pax_person_curve_long.parquet").to_pandas()
daily = pq.read_table(src / "pax_5min_valid_days.parquet").to_pandas()

keys = ["cycle", "SEQN"]
eligible = qc[qc.curve_eligible_primary == True].copy()
expected_n = int(report["participants_curve_eligible"])
if len(eligible) != expected_n or len(curves) != expected_n * 288:
    raise RuntimeError("Participant/curve dimension mismatch")
counts = curves.groupby(keys).size()
if not (counts == 288).all() or set(curves.bin5.unique()) != set(range(288)):
    raise RuntimeError("Each eligible participant must have exactly bins 0..287")
if not np.isfinite(curves.mims_interpolated).all() or (curves.mims_interpolated < 0).any():
    raise RuntimeError("Interpolated curve contains non-finite or negative values")
if not (eligible.valid_days >= 4).all() or not (eligible.observed_bins >= 274).all() or not (eligible.missing_bins <= 14).all():
    raise RuntimeError("Eligibility thresholds are inconsistent")
if not (eligible.valid_days == eligible.valid_weekdays + eligible.valid_weekend_days).all():
    raise RuntimeError("Person weekday/weekend valid-day reconciliation failed")
if not (curves.contributing_days == curves.contributing_weekdays + curves.contributing_weekend_days).all():
    raise RuntimeError("Bin weekday/weekend contribution reconciliation failed")
interp_count = curves.groupby(keys).was_interpolated.sum().reset_index(name="independent_missing_bins")
chk = eligible.merge(interp_count, on=keys, validate="one_to_one")
if not (chk.missing_bins == chk.independent_missing_bins).all():
    raise RuntimeError("Interpolated-bin count differs from pre-interpolation missing count")

# Independent recomputation for a deterministic 40-person sample from day-level bins.
sample_keys = eligible.sort_values(keys).iloc[::max(1, len(eligible)//40), :].head(40)[keys]
sample_daily = daily.merge(sample_keys, on=keys, how="inner", validate="many_to_many")
sample_daily = sample_daily[sample_daily.bin_valid_primary == True]
recomputed = sample_daily.groupby(keys + ["bin5"]).agg(
    contributing_days_check=("mims_5min_mean", "count"),
    mims_observed_check=("mims_5min_mean", "mean"),
).reset_index()
recomputed.loc[recomputed.contributing_days_check < 2, "mims_observed_check"] = np.nan
observed = curves.merge(sample_keys, on=keys, how="inner", validate="many_to_many").merge(
    recomputed, on=keys + ["bin5"], how="left", validate="one_to_one"
)
both = observed.mims_observed.notna() & observed.mims_observed_check.notna()
max_abs = float(np.max(np.abs(observed.loc[both, "mims_observed"] - observed.loc[both, "mims_observed_check"]))) if both.any() else np.nan
if not np.isclose(max_abs, 0.0, atol=1e-12):
    raise RuntimeError(f"Independent 5-min recomputation mismatch: {max_abs}")
if not (observed.mims_observed.isna() == observed.mims_observed_check.isna()).all():
    raise RuntimeError("Independent missing-bin recomputation mismatch")

summary = {
    "status": "PASS",
    "eligible_participants": expected_n,
    "curve_rows": int(len(curves)),
    "curve_columns": 288,
    "participants_with_interpolation": int((eligible.missing_bins > 0).sum()),
    "median_missing_bins": float(eligible.missing_bins.median()),
    "maximum_missing_bins": int(eligible.missing_bins.max()),
    "median_valid_days": float(eligible.valid_days.median()),
    "participants_with_2plus_weekdays_and_1plus_weekend": int(((eligible.valid_weekdays >= 2) & (eligible.valid_weekend_days >= 1)).sum()),
    "independent_recomputation_participants": int(len(sample_keys)),
    "independent_recomputation_max_abs_error": max_abs,
    "finite_nonnegative_gate": True,
    "weekday_weekend_reconciliation_gate": True,
}
pd.DataFrame([summary]).to_csv(res / "pax_stage3_summary.csv", index=False)
eligible[["cycle", "SEQN", "valid_days", "valid_weekdays", "valid_weekend_days", "observed_bins", "missing_bins"]].to_csv(
    res / "pax_stage3_participant_qc.csv", index=False
)
with open(res / "stage3_validation.json", "w", encoding="utf-8") as f:
    json.dump(summary, f, indent=2, ensure_ascii=False)
print(json.dumps(summary, indent=2, ensure_ascii=False))
