#!/usr/bin/env python3
"""Read a small number of adolescent PAX records without materializing XPT."""

from __future__ import annotations
import json
import pathlib
import sys

import pandas as pd
import pyreadstat


def main(project: str) -> None:
    root = pathlib.Path(project).resolve()
    raw = pathlib.Path("@XPT_ROOT@")
    # Stage-1 exports are deliberately not parsed in Python. A small CSV of IDs
    # is produced by R before this probe.
    ids = pd.read_csv(root / "metadata" / "adolescent_ids_stage1.csv")
    report: dict[str, object] = {}
    for cycle in ("G", "H"):
        wanted = set(ids.loc[ids["cycle"] == cycle, "SEQN"].head(10).astype(int))
        hd, _ = pyreadstat.read_xport(
            str(raw / f"PAXHD_{cycle}.XPT"),
            usecols=["SEQN", "PAXSTS", "PAXFDAY", "PAXFTIME", "PAXETLDY"],
        )
        hd = hd[hd["SEQN"].astype(int).isin(wanted)].copy()
        got = []
        rows = []
        reader = pyreadstat.read_file_in_chunks(
            pyreadstat.read_xport,
            str(raw / f"PAXMIN_{cycle}.XPT"),
            chunksize=250_000,
            usecols=[
                "SEQN", "PAXDAYM", "PAXDAYWM", "PAXSSNMP", "PAXTSM",
                "PAXMTSM", "PAXPREDM", "PAXTRANM", "PAXQFM",
            ],
        )
        for chunk, _meta in reader:
            hit = chunk[chunk["SEQN"].astype(int).isin(wanted)]
            if not hit.empty:
                rows.append(hit)
                got.extend(hit["SEQN"].astype(int).unique().tolist())
            if len(set(got)) >= min(3, len(wanted)) and sum(len(x) for x in rows) >= 10_000:
                break
        minute = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
        if not minute.empty:
            minute = minute[minute["SEQN"].astype(int).isin(sorted(set(got))[:3])]
        hd.to_csv(root / "results" / "qc" / f"pax_probe_header_{cycle}.csv", index=False)
        minute.to_csv(root / "results" / "qc" / f"pax_probe_minute_{cycle}.csv", index=False)
        report[cycle] = {
            "wanted_ids": sorted(wanted),
            "header_ids_found": sorted(hd["SEQN"].astype(int).unique().tolist()),
            "minute_ids_found": sorted(minute["SEQN"].astype(int).unique().tolist()) if not minute.empty else [],
            "minute_rows_saved": int(len(minute)),
            "value_examples": {
                col: sorted(minute[col].dropna().astype(str).unique().tolist())[:20]
                for col in ["PAXDAYM", "PAXDAYWM", "PAXPREDM", "PAXTRANM"]
            } if not minute.empty else {},
        }
    with open(root / "results" / "qc" / "pax_probe_summary.json", "w", encoding="utf-8") as handle:
        json.dump(report, handle, ensure_ascii=False, indent=2)
    print("PAX value probe PASS")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Usage: 06_probe_pax_values.py PROJECT_DIR")
    main(sys.argv[1])
