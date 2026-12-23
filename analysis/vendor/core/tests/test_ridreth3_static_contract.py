from __future__ import annotations

import pathlib
import re
import unittest


ROOT = pathlib.Path(__file__).resolve().parents[1]


class Ridreth3StaticContractTests(unittest.TestCase):
    def test_primary_configuration_uses_ridreth3(self) -> None:
        analysis = (ROOT / "config" / "analysis.yml").read_text(encoding="utf-8")
        self.assertRegex(analysis, r"(?m)^\s*race_ethnicity_variable:\s*RIDRETH3\s*$")

    def test_covariate_contracts_use_ridreth3(self) -> None:
        for relative in (
            "config/stage6_covariate_mi_contract_2026-08-27.yml",
        ):
            text = (ROOT / relative).read_text(encoding="utf-8")
            self.assertIn("RIDRETH3", text, relative)
            self.assertNotIn("RIDRETH1", text, relative)

    def test_active_source_has_no_ridreth1_dependency(self) -> None:
        active = [
            "scripts/01_raw_data_audit.R",
            "scripts/02_build_mec_frame.R",
            "scripts/21_build_stage5_analysis_domains.R",
            "scripts/22_validate_stage5_domains.R",
            "scripts/24_build_stage6_covariates_mi.R",
            "scripts/27_fit_primary_fpc_survey_models.R",
            "scripts/29_build_selection_weights.R",
            "scripts/31_fit_selection_weighted_models.R",
            "scripts/33_fit_fpc_sex_interactions.R",
            "scripts/67_fit_secondary_selection_weighted.R",
            "scripts/stage10_sensitivity_utils.R",
            "scripts/stage11_gmm_dxa_utils.R",
            "scripts/stage14_utils.R",
        ]
        offenders = []
        for relative in active:
            if "RIDRETH1" in (ROOT / relative).read_text(encoding="utf-8"):
                offenders.append(relative)
        self.assertEqual([], offenders)

    def test_six_category_labels_are_canonical(self) -> None:
        utility = (ROOT / "scripts" / "covariate_utils.R").read_text(encoding="utf-8")
        expected = (
            "Mexican American",
            "Other Hispanic",
            "Non-Hispanic White",
            "Non-Hispanic Black",
            "Non-Hispanic Asian",
            "Other or multiracial",
        )
        for label in expected:
            self.assertIn(label, utility)
        self.assertRegex(utility, re.compile(r"c\(1L?,\s*2L?,\s*3L?,\s*4L?,\s*6L?,\s*7L?\)"))


if __name__ == "__main__":
    unittest.main()
