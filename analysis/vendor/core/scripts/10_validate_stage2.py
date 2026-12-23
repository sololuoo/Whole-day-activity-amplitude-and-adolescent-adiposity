#!/usr/bin/env python3
"""Independent participant/day-level audit for formal PAX stage 2."""
from __future__ import annotations
import json, pathlib, sys
import pandas as pd
import pyarrow.parquet as pq

root = pathlib.Path(sys.argv[1]).resolve()
src = root / "data_derived" / "pax_stage2"
res = root / "results" / "qc"
res.mkdir(parents=True, exist_ok=True)

headers = pd.read_csv(src / "pax_header_adolescent.csv")
days = pd.read_csv(src / "pax_day_qc.csv")
with open(src / "stage2_processing_report.json", encoding="utf-8") as f:
    reports = json.load(f)

if days.duplicated(["cycle", "SEQN", "protocol_day"]).any():
    raise RuntimeError("Duplicate participant/protocol-day rows")
if not (days["valid_minutes"] == days["valid_wake_minutes"] + days["valid_sleep_minutes"]).all():
    raise RuntimeError("Wake/sleep valid-minute reconciliation failed")
if not (days["valid_day_primary"] == (days["valid_minutes"] >= 1200)).all():
    raise RuntimeError("Primary valid-day rule is inconsistent")

per = days.groupby(["cycle", "SEQN"]).agg(
    recorded_days=("protocol_day", "size"),
    valid_days=("valid_day_primary", "sum"),
    total_valid_minutes=("valid_minutes", "sum"),
    median_valid_minutes_per_recorded_day=("valid_minutes", "median"),
    total_transition_minutes=("transition_minutes", "sum"),
).reset_index()
per["eligible_4days_primary"] = per["valid_days"] >= 4
per.to_csv(res / "pax_stage2_participant_qc.csv", index=False)

cycle_summary = []
for report in reports:
    c = report["cycle"]
    p = per[per.cycle == c]
    d = days[days.cycle == c]
    parquet_rows = pq.ParquetFile(src / "pax_minutes" / f"cycle_{c}.parquet").metadata.num_rows
    cycle_summary.append({
        "cycle": c,
        "frozen_adolescent_ids": report["frozen_adolescent_ids"],
        "header_status1": report["header_status1"],
        "minute_participants": report["selected_minute_participants"],
        "minute_rows": parquet_rows,
        "valid_minutes": report["invalid_counts"]["valid_minutes"],
        "valid_days": int(d.valid_day_primary.sum()),
        "participants_ge4_valid_days": int(p.eligible_4days_primary.sum()),
        "median_valid_days": float(p.valid_days.median()),
        "median_valid_minutes_per_recorded_day": float(d.valid_minutes.median()),
        "reconstruction_errors": int(sum(report["reconstruction"].values())),
    })
cycle_df = pd.DataFrame(cycle_summary)
cycle_df.to_csv(res / "pax_stage2_cycle_summary.csv", index=False)

flow = pd.DataFrame([
    {"step": "primary_age_144_239_months", "n": int(sum(r["frozen_adolescent_ids"] for r in reports))},
    {"step": "pax_header_status_1", "n": int(sum(r["header_status1"] for r in reports))},
    {"step": "has_selected_minute_records", "n": int(per.SEQN.nunique())},
    {"step": "at_least_1_valid_day", "n": int((per.valid_days >= 1).sum())},
    {"step": "at_least_4_valid_days", "n": int(per.eligible_4days_primary.sum())},
])
flow.to_csv(res / "pax_stage2_flow.csv", index=False)

status = {
    "status": "PASS",
    "primary_age_rule": "RIDEXAGM >=144 and <240 months",
    "valid_minute_rule": "PAXPREDM in {1,2}, PAXQFM=0, PAXMTSM>=0; transition minutes retained",
    "valid_day_rule": ">=1200 valid minutes",
    "participant_rule": ">=4 valid days",
    "participants_eligible": int(per.eligible_4days_primary.sum()),
    "valid_days": int(days.valid_day_primary.sum()),
    "reconstruction_errors": int(cycle_df.reconstruction_errors.sum()),
}
with open(res / "stage2_validation.json", "w", encoding="utf-8") as f:
    json.dump(status, f, indent=2, ensure_ascii=False)
print(json.dumps({"status": status, "cycle_summary": cycle_summary}, indent=2, ensure_ascii=False))
