#!/usr/bin/env python3
"""Apply Stage 2 gates, standardize retained features, and freeze hashes."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path("@HISTORY_STAGE@")
OUT = ROOT / "results/stage2"
MANIFEST = ROOT / "metadata/exposure_freeze_sha256.csv"


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while block := handle.read(1024 * 1024):
            digest.update(block)
    return digest.hexdigest()


def verify_manifest(path: Path = MANIFEST) -> bool:
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    return all(
        Path(row["absolute_path"]).is_file()
        and sha256_file(Path(row["absolute_path"])) == row["sha256"]
        for row in rows
    )


def weighted_mean_sd(values: pd.Series, weights: pd.Series) -> tuple[float, float]:
    keep = np.isfinite(values) & np.isfinite(weights) & (weights > 0)
    x = np.asarray(values[keep], dtype=float)
    w = np.asarray(weights[keep], dtype=float)
    w = w / w.sum()
    mean = float(np.sum(w * x))
    sd = float(np.sqrt(np.sum(w * (x - mean) ** 2)))
    return mean, sd


def weighted_correlation(x: pd.Series, y: pd.Series, weights: pd.Series) -> float:
    keep = np.isfinite(x) & np.isfinite(y) & np.isfinite(weights) & (weights > 0)
    xv = np.asarray(x[keep], dtype=float)
    yv = np.asarray(y[keep], dtype=float)
    wv = np.asarray(weights[keep], dtype=float)
    wv = wv / wv.sum()
    xc = xv - np.sum(wv * xv)
    yc = yv - np.sum(wv * yv)
    return float(np.sum(wv * xc * yc) / np.sqrt(np.sum(wv * xc**2) * np.sum(wv * yc**2)))


def coverage_row(frame: pd.DataFrame, variable: str, block: str) -> dict[str, object]:
    finite = np.isfinite(frame[variable])
    domain_a = frame["domain_a"].astype(bool)
    domain_b = frame["domain_b"].astype(bool)
    return {
        "block": block,
        "variable": variable,
        "exposure_available_n": int(finite.sum()),
        "exposure_denominator_n": len(frame),
        "exposure_fraction": float(finite.mean()),
        "domain_a_available_n": int((finite & domain_a).sum()),
        "domain_a_denominator_n": int(domain_a.sum()),
        "domain_a_fraction": float((finite & domain_a).sum() / domain_a.sum()),
        "domain_b_available_n": int((finite & domain_b).sum()),
        "domain_b_denominator_n": int(domain_b.sum()),
        "domain_b_fraction": float((finite & domain_b).sum() / domain_b.sum()),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if args.verify:
        if not verify_manifest():
            raise SystemExit("exposure freeze hash verification failed")
        print("EXPOSURE_FREEZE_HASH_GUARD_PASS")
        return

    contract = json.loads((ROOT / "config/analysis_contract.json").read_text())
    quantity_qc = json.loads((OUT / "quantity_intensity_qc.json").read_text())
    timing_build = json.loads((OUT / "timing_build_qc.json").read_text())
    timing_stability = json.loads((OUT / "timing_stability_qc.json").read_text())
    regularity_qc = json.loads((OUT / "regularity_qc.json").read_text())
    roster = pd.read_csv(ROOT / "metadata/stage2_opaque_roster.csv")
    quantity = pd.read_parquet(OUT / "quantity_intensity_features.parquet")
    timing = pd.read_parquet(OUT / "timing_scores.parquet")
    regularity = pd.read_parquet(OUT / "regularity_features.parquet")
    frame = roster.merge(quantity, on=["cycle", "SEQN"], how="left", validate="one_to_one")
    frame = frame.merge(timing, on=["cycle", "SEQN"], how="left", validate="one_to_one")
    frame = frame.merge(regularity, on=["cycle", "SEQN"], how="left", validate="one_to_one")
    if len(frame) != 1830 or frame.duplicated(["cycle", "SEQN"]).any():
        raise RuntimeError("freeze merge contract failed")

    candidates = [("Quantity", "mean_mims")]
    candidates.extend(("Intensity", variable) for variable in quantity_qc["retained_intensity"])
    candidates.extend(
        [
            ("Regularity", "overall_interdaily_stability"),
            ("Regularity", "overall_intradaily_variability"),
        ]
    )
    if timing_stability["timing_overall_gate"]:
        timing_dictionary = pd.read_csv(OUT / "timing_dictionary.csv")
        candidates.extend(
            ("Timing", variable)
            for variable in timing_dictionary.loc[
                timing_dictionary["role"] == "primary_retained", "variable"
            ]
        )

    coverage = pd.DataFrame(
        [coverage_row(frame, variable, block) for block, variable in candidates]
    )
    exposure_gate = float(contract["coverage_gate"]["exposure_cohort"])
    domain_gate = float(contract["coverage_gate"]["each_primary_domain"])
    coverage["coverage_gate"] = (
        (coverage["exposure_fraction"] >= exposure_gate)
        & (coverage["domain_a_fraction"] >= domain_gate)
        & (coverage["domain_b_fraction"] >= domain_gate)
    )
    coverage.to_csv(OUT / "feature_coverage.csv", index=False)

    retained = {
        block: coverage.loc[
            (coverage["block"] == block) & coverage["coverage_gate"], "variable"
        ].tolist()
        for block in ["Quantity", "Intensity", "Timing", "Regularity"]
    }
    if retained["Quantity"] != ["mean_mims"]:
        raise RuntimeError("mandatory Quantity coverage gate failed")

    correlations = []
    if len(retained["Regularity"]) == 2:
        correlation = weighted_correlation(
            frame[retained["Regularity"][0]],
            frame[retained["Regularity"][1]],
            frame["WTMEC4YR"],
        )
        correlations.append(
            {
                "block": "Regularity",
                "variable_1": retained["Regularity"][0],
                "variable_2": retained["Regularity"][1],
                "weighted_correlation": correlation,
            }
        )
        if abs(correlation) >= float(contract["within_block_max_abs_correlation"]):
            retained["Regularity"] = ["overall_interdaily_stability"]
    pd.DataFrame(correlations).to_csv(OUT / "within_block_correlations.csv", index=False)

    frozen = frame[["cycle", "SEQN", "SDMVSTRA", "SDMVPSU", "WTMEC4YR"]].copy()
    standardization_rows = []
    for block in ["Quantity", "Intensity", "Timing", "Regularity"]:
        for variable in retained[block]:
            mean, sd = weighted_mean_sd(frame[variable], frame["WTMEC4YR"])
            if not np.isfinite(sd) or sd <= 0:
                raise RuntimeError(f"invalid standardization scale: {variable}")
            destination = {
                "mean_mims": "quantity_z",
                "intensity_gradient": "intensity_gradient_z",
                "M60": "M60_z",
                "overall_interdaily_stability": "regularity_is_z",
                "overall_intradaily_variability": "regularity_iv_z",
            }.get(variable, f"{variable}_z")
            frozen[destination] = (frame[variable] - mean) / sd
            standardization_rows.append(
                {
                    "block": block,
                    "source_variable": variable,
                    "frozen_variable": destination,
                    "weighted_mean": mean,
                    "weighted_sd": sd,
                    "finite_n": int(np.isfinite(frame[variable]).sum()),
                }
            )
    frozen = frozen.sort_values(["cycle", "SEQN"])
    frozen_path = OUT / "frozen_activity_architecture.parquet"
    frozen.to_parquet(frozen_path, index=False)
    pd.DataFrame(standardization_rows).to_csv(
        OUT / "frozen_feature_dictionary.csv", index=False
    )

    stage2_scripts = [
        ROOT / "scripts/03_build_quantity_intensity.py",
        ROOT / "scripts/03_plot_quantity_intensity.R",
        ROOT / "scripts/04_build_timing.py",
        ROOT / "scripts/04_residualize_timing.R",
        ROOT / "scripts/04_finalize_timing.py",
        ROOT / "scripts/04_bootstrap_timing.py",
        ROOT / "scripts/04_plot_timing.R",
        ROOT / "scripts/05_build_regularity.py",
    ]
    forbidden = ["total_fat", "trunk_fat", "BMI", "waist", "obesity"]
    forbidden_hits = {
        str(path.relative_to(ROOT)): [token for token in forbidden if token in path.read_text()]
        for path in stage2_scripts
    }
    forbidden_hits = {key: value for key, value in forbidden_hits.items() if value}

    manifest_files = [
        frozen_path,
        ROOT / "config/analysis_contract.json",
        ROOT / "config/paths.json",
        ROOT / "config/seeds.json",
        ROOT / "metadata/input_manifest_sha256.csv",
        ROOT / "metadata/stage2_opaque_roster.csv",
        OUT / "quantity_intensity_features.parquet",
        OUT / "quantity_intensity_qc.json",
        OUT / "timing_scores.parquet",
        OUT / "timing_build_qc.json",
        OUT / "timing_stability_qc.json",
        OUT / "regularity_features.parquet",
        OUT / "regularity_qc.json",
        ROOT / "scripts/02_export_stage2_roster.R",
        *stage2_scripts,
        ROOT / "scripts/06_freeze_exposures.py",
    ]
    manifest_rows = [
        {
            "absolute_path": str(path),
            "bytes": path.stat().st_size,
            "sha256": sha256_file(path),
        }
        for path in sorted(set(manifest_files), key=str)
    ]
    with MANIFEST.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["absolute_path", "bytes", "sha256"])
        writer.writeheader()
        writer.writerows(manifest_rows)

    timing_status = (
        "retained"
        if timing_stability["timing_overall_gate"]
        else "failed_low_dimensional_retention_gate"
    )
    validation = {
        "participant_n": len(frozen),
        "retained_blocks": retained,
        "timing_block_status": timing_status,
        "quantity_intensity_qc_pass": quantity_qc["all_checks_passed"],
        "regularity_qc_pass": regularity_qc["all_checks_passed"],
        "all_retained_features_pass_coverage": bool(coverage.loc[coverage["variable"].isin(sum(retained.values(), [])), "coverage_gate"].all()),
        "forbidden_token_hits": forbidden_hits,
        "frozen_columns": frozen.columns.tolist(),
        "hash_manifest_rows": len(manifest_rows),
        "hash_guard_pass": verify_manifest(),
        "new_outcome_models_started": False,
        "outcome_values_accessed": False,
    }
    validation["all_checks_passed"] = bool(
        validation["participant_n"] == 1830
        and validation["quantity_intensity_qc_pass"]
        and validation["regularity_qc_pass"]
        and validation["all_retained_features_pass_coverage"]
        and not forbidden_hits
        and validation["hash_guard_pass"]
    )
    (OUT / "stage2_validation.json").write_text(json.dumps(validation, indent=2) + "\n")
    if not validation["all_checks_passed"]:
        raise RuntimeError("Stage 2 exposure freeze validation failed")


if __name__ == "__main__":
    main()
