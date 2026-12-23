from __future__ import annotations

import pathlib
import unittest


ROOT = pathlib.Path(__file__).resolve().parents[1]


class FullRebuildContractTests(unittest.TestCase):
    def test_runner_contains_ordered_stage_markers(self) -> None:
        runner = (ROOT / "scripts" / "run_full_rebuild.sh").read_text(encoding="utf-8")
        markers = [
            "00_environment_check.R",
            "07b_process_pax_cycle_onepass.py",
            "13_stage4_fpca.R",
            "24_build_stage6_covariates_mi.R",
            "27_fit_primary_fpc_survey_models.R",
            "39_stage5_gmm_multistart_candidates.R",
            "50_build_accelerometer_sensitivity_curves.py",
            "62_build_secondary_outcome_domains.R",
            "70a_refresh_submission_integration_contract.R",
            "71_build_table1_submission.R",
            "79a_build_supplementary_figures_S1_S7.R",
            "79b_validate_supplementary_figures_S1_S7.R",
            "79c_audit_supplementary_figure_text.py",
            "76_build_corrected_manuscript_text.R",
            "79_assemble_supplementary_S1_S8.R",
            "81_finalize_reproducibility.R",
        ]
        positions = [runner.index(marker) for marker in markers]
        self.assertEqual(positions, sorted(positions))
        self.assertIn("set -euo pipefail", runner)
        self.assertIn("RIDRETH3_FULL_REBUILD_PASS", runner)

    def test_finalizer_checks_corrected_assets(self) -> None:
        finalizer = (ROOT / "scripts" / "81_finalize_reproducibility.R").read_text(encoding="utf-8")
        for token in (
            "RIDRETH3",
            "Non-Hispanic Asian",
            "reproducibility_manifest.yml",
            "reproducibility_file_hashes.csv",
            "sessionInfo.txt",
            "Table 1",
            "Figure 3",
            "S1",
            "S8",
        ):
            self.assertIn(token, finalizer)

    def test_targets_file_covers_all_analysis_phases(self) -> None:
        targets = (ROOT / "_targets.R").read_text(encoding="utf-8")
        for token in (
            "stage01",
            "stage2_pax",
            "stage3_curves",
            "stage4_exposure",
            "stage5_domains",
            "stage6_mi",
            "stage7_primary",
            "stage8_selection",
            "stage9_interactions",
            "stage10_sensitivity",
            "stage11_gmm_dxa",
            "stage12_accelerometer",
            "stage13_weekday_weekend",
            "stage14_secondary",
            "submission_assets",
            "reproducibility_final",
        ):
            self.assertIn(token, targets)

    def test_gmm_bootstrap_respects_runtime_cpu_cap(self) -> None:
        script = (ROOT / "scripts" / "40_stage5_gmm_bootstrap.R").read_text(encoding="utf-8")
        self.assertIn('Sys.getenv("OMP_NUM_THREADS"', script)
        self.assertNotIn("min(24L", script)


if __name__ == "__main__":
    unittest.main()
