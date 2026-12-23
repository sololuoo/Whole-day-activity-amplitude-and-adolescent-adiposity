#!/usr/bin/env python3
from __future__ import annotations
import json, pathlib, sys
import pandas as pd
import pyarrow.parquet as pq

root = pathlib.Path(sys.argv[1]).resolve()
out = root / "data_derived" / "pax_stage2"
reports, headers, days = [], [], []
for cycle in ("G", "H"):
    with open(out / "cycles" / f"stage2_report_{cycle}.json", encoding="utf-8") as f:
        report = json.load(f)
    pf = pq.ParquetFile(out / "pax_minutes" / f"cycle_{cycle}.parquet")
    if pf.metadata.num_rows != report["selected_minute_rows"]:
        raise RuntimeError(f"Published Parquet row mismatch for {cycle}")
    if sum(report["reconstruction"].values()) or report["duplicate_seqn_sample_rows"]:
        raise RuntimeError(f"Failed reconstruction report for {cycle}")
    reports.append(report)
    headers.append(pd.read_csv(out / "cycles" / f"pax_header_{cycle}.csv"))
    days.append(pd.read_csv(out / "cycles" / f"pax_day_qc_{cycle}.csv"))
pd.concat(headers, ignore_index=True).to_csv(out / "pax_header_adolescent.csv", index=False)
pd.concat(days, ignore_index=True).to_csv(out / "pax_day_qc.csv", index=False)
with open(out / "stage2_processing_report.json", "w", encoding="utf-8") as f:
    json.dump(reports, f, indent=2)
print("Stage 2 one-pass finalization PASS")

