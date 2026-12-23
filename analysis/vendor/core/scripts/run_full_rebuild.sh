#!/usr/bin/env bash
set -euo pipefail

project_root="@CORE_STAGE@"
stage12_run_id="${1:-ridreth3_20260827}"
cd "$project_root"

run_r() {
  local script="$1"
  shift
  printf 'RUN R %s\n' "$script"
  Rscript "scripts/$script" "$project_root" "$@"
}

run_py() {
  local script="$1"
  shift
  printf 'RUN PY %s\n' "$script"
  python "scripts/$script" "$project_root" "$@"
}

python -m unittest discover -s tests -p 'test_*.py' -v
Rscript tests/test_ridreth3_contract.R "$project_root"

run_r 00_environment_check.R
run_r 01_raw_data_audit.R
run_r 02_build_mec_frame.R
run_r 90_validate_stage01.R
run_r 03_finalize_stage01.R
run_r 04_write_renv_lock.R
run_r 05_export_adolescent_ids.R

run_py 07b_process_pax_cycle_onepass.py G
run_py 07b_process_pax_cycle_onepass.py H
run_py 07c_finalize_pax_stage2.py
run_py 10_validate_stage2.py

run_py 08_build_24h_curves.py
run_r 09_import_curve_to_r.R
run_py 11_validate_stage3.py

run_r 12_stage4_preflight.R
run_r 13_stage4_fpca.R
run_r 13a_diagnose_fpca_gate.R
run_r 16_stage4_review_fpca.R
run_r 14_stage4_gmm.R
run_r 17_stage4_review_gmm.R
run_r 15_stage4_figures.R
run_r 18_stage4_freeze_and_audit.R
run_r 19_verify_exposure_freeze.R

run_r 20_audit_stage5_domain_inputs.R
run_r 21_build_stage5_analysis_domains.R
run_r 22_validate_stage5_domains.R
run_r 23_verify_stage5_domain_freeze.R

run_r 24_build_stage6_covariates_mi.R
run_r 24a_freeze_stage6_alias_amendment.R
run_r 25_verify_stage6_covariate_mi_freeze.R
run_r 26_review_stage6_covariates_mi.R

run_r 27_fit_primary_fpc_survey_models.R
run_r 28_validate_primary_fpc_models.R

run_r 29_build_selection_weights.R
run_r 30_validate_selection_weights.R
run_r 30a_verify_selection_weight_freeze.R
run_r 31_fit_selection_weighted_models.R
run_r 32_validate_selection_weighted_models.R

run_r 33_fit_fpc_sex_interactions.R
run_r 34_validate_fpc_sex_interactions.R

run_r 35_fit_logit_nonlinearity_sensitivities.R
run_r 36_fit_influence_age_sensitivities.R
run_r 37_fit_cycle_covariate_sensitivities.R
run_r 38_validate_remaining_fpc_sensitivities.R

run_r 39_stage5_gmm_multistart_candidates.R
run_r 40_stage5_gmm_bootstrap.R
run_r 41_stage5_gmm_select_audit.R
run_r 42_validate_stage5_gmm.R
run_r 43_stage5_gmm_figure.R
run_r 44_stage5_gmm_report.R

run_r 45_verify_gmm_dxa_prerequisites.R
run_r 46_fit_gmm_dxa_secondary.R
run_r 47_validate_gmm_dxa_secondary.R
run_r 48_report_gmm_dxa_secondary.R
run_r 49_plot_gmm_dxa_secondary.R

run_py 50_build_accelerometer_sensitivity_curves.py "$stage12_run_id"
run_r 51_fit_accelerometer_sensitivity_models.R "$stage12_run_id"
run_r 52_validate_accelerometer_sensitivity.R "$stage12_run_id"
run_py 53_audit_transition_validity.py "$stage12_run_id"
run_r 54_report_accelerometer_sensitivity.R "$stage12_run_id"

run_r 55_fit_transform_smoothing_sensitivities.R
run_r 56_validate_transform_smoothing_sensitivities.R
run_r 57_report_transform_smoothing_sensitivities.R

run_py 58_build_weekday_weekend_curves.py
run_r 59_fit_weekday_weekend_metrics.R
run_r 60_validate_weekday_weekend_metrics.R
run_r 61_report_weekday_weekend_metrics.R

run_r 62_build_secondary_outcome_domains.R
run_r 63_validate_secondary_outcome_domains.R
run_r 64_build_secondary_covariate_mi.R
run_r 65_fit_secondary_primary_models.R
run_r 66_fit_secondary_sensitivities.R
run_r 67_fit_secondary_selection_weighted.R
run_r 68_validate_secondary_models.R
run_r 69_plot_secondary_outcomes.R
run_r 70_report_secondary_outcomes.R

run_r 70a_refresh_submission_integration_contract.R
run_r 71_build_table1_submission.R
run_r 72_build_figure3_submission.R
run_r 73_validate_submission_integration.R
python scripts/74_audit_figure3_pdf_effective_text.py "$project_root/figures/manuscript_integration/v1"
run_r 75_build_figure12_submission.R
run_r 77_validate_figure12_submission.R
run_py 78_audit_figure12_effective_exports.py
run_r 79a_build_supplementary_figures_S1_S7.R
run_r 79b_validate_supplementary_figures_S1_S7.R
Rscript tests/test_supplementary_figures_v3_science.R "$project_root"
.venv-figure-audit/bin/python scripts/79c_audit_supplementary_figure_text.py "$project_root"
run_r 76_build_corrected_manuscript_text.R
run_r 79_assemble_supplementary_S1_S8.R
run_r 80_validate_supplementary_manuscript.R
run_r 81_finalize_reproducibility.R

printf 'RIDRETH3_FULL_REBUILD_PASS\n'
