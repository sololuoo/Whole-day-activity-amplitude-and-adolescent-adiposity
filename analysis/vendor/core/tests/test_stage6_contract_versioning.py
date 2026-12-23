from __future__ import annotations

import pathlib
import unittest


ROOT = pathlib.Path(__file__).resolve().parents[1]
LEGACY = "stage6_covariate_mi_contract.yml"
CORRECTED = "stage6_covariate_mi_contract_2026-08-27.yml"
SELECTION_LEGACY = "stage8_selection_weight_contract.yml"
SELECTION_CORRECTED = "stage8_selection_weight_contract_2026-08-27.yml"
GMM_DXA_LEGACY = "stage11_gmm_dxa_secondary_contract.yml"
GMM_DXA_CORRECTED = "stage11_gmm_dxa_secondary_contract_2026-08-27.yml"
SUPPLEMENT_LEGACY = "supplementary_submission_contract_v1.yml"
SUPPLEMENT_V2 = "supplementary_submission_contract_v2_ridreth3.yml"
SUPPLEMENT_CORRECTED = "supplementary_submission_contract_v3_ridreth3.yml"


class Stage6ContractVersioningTests(unittest.TestCase):
    def test_legacy_contract_is_preserved_as_ridreth1_history(self) -> None:
        text = (ROOT / "config" / LEGACY).read_text(encoding="utf-8")
        self.assertIn("variable: RIDRETH1", text)
        self.assertNotIn("Non-Hispanic Asian", text)

    def test_active_builder_writes_dated_corrected_contract(self) -> None:
        text = (ROOT / "scripts" / "24_build_stage6_covariates_mi.R").read_text(encoding="utf-8")
        self.assertIn(CORRECTED, text)
        self.assertNotIn('file.path(root, "config", "stage6_covariate_mi_contract.yml")', text)

    def test_builder_uses_yaml_roundtrip_stable_atomic_vectors(self) -> None:
        text = (ROOT / "scripts" / "24_build_stage6_covariates_mi.R").read_text(encoding="utf-8")
        contract_block = text.split("contract <- list(", 1)[1].split("contract_path <-", 1)[0]
        self.assertNotIn("as.list(", contract_block)
        self.assertIn('primary_exposures = paste0("fpc_svy_z", 1:4)', text)
        self.assertIn("valid_range = c(0, 5)", text)
        self.assertIn("round(range(age_ref), 7L)", text)

    def test_dated_contract_is_six_category_ridreth3(self) -> None:
        text = (ROOT / "config" / CORRECTED).read_text(encoding="utf-8")
        self.assertIn("version: 1.1.0-ridreth3-correction", text)
        self.assertIn("variable: RIDRETH3", text)
        self.assertIn("Non-Hispanic Asian", text)

    def test_active_consumers_use_dated_corrected_contract(self) -> None:
        consumers = (
            "scripts/25_verify_stage6_covariate_mi_freeze.R",
            "scripts/26_review_stage6_covariates_mi.R",
            "scripts/27_fit_primary_fpc_survey_models.R",
            "scripts/31_fit_selection_weighted_models.R",
            "scripts/33_fit_fpc_sex_interactions.R",
            "scripts/46_fit_gmm_dxa_secondary.R",
            "scripts/51_fit_accelerometer_sensitivity_models.R",
            "scripts/55_fit_transform_smoothing_sensitivities.R",
            "scripts/65_fit_secondary_primary_models.R",
            "scripts/66_fit_secondary_sensitivities.R",
            "scripts/67_fit_secondary_selection_weighted.R",
            "scripts/68_validate_secondary_models.R",
            "scripts/stage10_sensitivity_utils.R",
        )
        for relative in consumers:
            text = (ROOT / relative).read_text(encoding="utf-8")
            self.assertIn(CORRECTED, text, relative)

    def test_selection_contract_is_append_only_versioned(self) -> None:
        legacy = (ROOT / "config" / SELECTION_LEGACY).read_text(encoding="utf-8")
        builder = (ROOT / "scripts" / "29_build_selection_weights.R").read_text(encoding="utf-8")
        self.assertIn("RIDRETH1", legacy)
        self.assertIn(SELECTION_CORRECTED, builder)
        for relative in ("scripts/30_validate_selection_weights.R", "scripts/30a_verify_selection_weight_freeze.R"):
            self.assertIn(SELECTION_CORRECTED, (ROOT / relative).read_text(encoding="utf-8"), relative)

    def test_gmm_dxa_contract_is_append_only_versioned(self) -> None:
        legacy = (ROOT / "config" / GMM_DXA_LEGACY).read_text(encoding="utf-8")
        corrected = (ROOT / "config" / GMM_DXA_CORRECTED).read_text(encoding="utf-8")
        utility = (ROOT / "scripts" / "stage11_gmm_dxa_utils.R").read_text(encoding="utf-8")
        self.assertIn("config/" + LEGACY, legacy)
        self.assertIn("config/" + CORRECTED, corrected)
        self.assertIn(GMM_DXA_CORRECTED, utility)

    def test_supplement_contract_is_append_only_versioned(self) -> None:
        legacy = (ROOT / "config" / SUPPLEMENT_LEGACY).read_text(encoding="utf-8")
        v2 = (ROOT / "config" / SUPPLEMENT_V2).read_text(encoding="utf-8")
        corrected = (ROOT / "config" / SUPPLEMENT_CORRECTED).read_text(encoding="utf-8")
        self.assertIn("supplementary_v1", legacy)
        self.assertIn("supplementary_v2_ridreth3", v2)
        self.assertIn("supplementary_v3_ridreth3", corrected)
        self.assertIn("supplementary_figures_v3_ridreth3", corrected)
        for relative in (
            "scripts/76_build_corrected_manuscript_text.R",
            "scripts/79_assemble_supplementary_S1_S8.R",
            "scripts/80_validate_supplementary_manuscript.R",
        ):
            self.assertIn(SUPPLEMENT_CORRECTED, (ROOT / relative).read_text(encoding="utf-8"), relative)
