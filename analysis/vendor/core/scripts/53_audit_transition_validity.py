#!/usr/bin/env python3
"""Audit overlap between PAX transition flags and the frozen usable-minute rule."""
import argparse, json
from pathlib import Path
import pyarrow.parquet as pq

ap = argparse.ArgumentParser(); ap.add_argument("project"); ap.add_argument("run_id"); args = ap.parse_args()
root = Path(args.project).resolve(); out = {}
for c in ("G", "H"):
    pf = pq.ParquetFile(root / "data_derived" / "pax_stage2" / "pax_minutes" / f"cycle_{c}.parquet")
    valid = transition = overlap = 0
    for b in pf.iter_batches(columns=["is_valid_minute", "is_transition"]):
        z = b.to_pandas(); v = z.is_valid_minute.fillna(False).astype(bool); t = z.is_transition.fillna(False).astype(bool)
        valid += int(v.sum()); transition += int(t.sum()); overlap += int((v & t).sum())
    out[c] = {"valid_minutes": valid, "transition_minutes": transition, "valid_transition_minutes": overlap}
qc = root / "results" / "qc" / "stage12_accelerometer_sensitivity" / args.run_id
qc.mkdir(parents=True, exist_ok=True)
with (qc / "transition_minute_overlap_audit.json").open("w", encoding="utf-8") as h: json.dump(out, h, indent=2)
print(json.dumps(out, indent=2)); print("STAGE12_TRANSITION_AUDIT_PASS")
