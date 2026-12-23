library(targets)

tar_option_set(
  packages = c("data.table", "haven", "yaml", "survey", "mice", "mclust", "ggplot2"),
  format = "rds",
  seed = 20260812L
)

project_dir <- normalizePath(getwd(), mustWork = TRUE)
stage12_run_id <- "ridreth3_targets_20260827"

run_command <- function(executable, arguments, label) {
  status <- system2(executable, arguments)
  if (!identical(status, 0L)) stop(label, " failed with exit code ", status)
  TRUE
}
run_r <- function(script, extra = character()) {
  run_command(file.path(R.home("bin"), "Rscript"), c(file.path(project_dir, "scripts", script), project_dir, extra), script)
}
run_py <- function(script, extra = character()) {
  run_command(Sys.which("python"), c(file.path(project_dir, "scripts", script), project_dir, extra), script)
}
run_r_group <- function(scripts) {
  for (script in scripts) run_r(script)
  TRUE
}

list(
  tar_target(stage01, {
    run_r_group(c("00_environment_check.R", "01_raw_data_audit.R", "02_build_mec_frame.R",
                  "90_validate_stage01.R", "03_finalize_stage01.R", "04_write_renv_lock.R",
                  "05_export_adolescent_ids.R"))
  }, cue = tar_cue(mode = "always")),
  tar_target(stage2_pax, {
    stage01
    run_py("07b_process_pax_cycle_onepass.py", "G")
    run_py("07b_process_pax_cycle_onepass.py", "H")
    run_py("07c_finalize_pax_stage2.py")
    run_py("10_validate_stage2.py")
  }, cue = tar_cue(mode = "always")),
  tar_target(stage3_curves, {
    stage2_pax
    run_py("08_build_24h_curves.py")
    run_r("09_import_curve_to_r.R")
    run_py("11_validate_stage3.py")
  }, cue = tar_cue(mode = "always")),
  tar_target(stage4_exposure, {
    stage3_curves
    run_r_group(c("12_stage4_preflight.R", "13_stage4_fpca.R", "13a_diagnose_fpca_gate.R",
                  "16_stage4_review_fpca.R", "14_stage4_gmm.R", "17_stage4_review_gmm.R",
                  "15_stage4_figures.R", "18_stage4_freeze_and_audit.R", "19_verify_exposure_freeze.R"))
  }, cue = tar_cue(mode = "always")),
  tar_target(stage5_domains, {
    stage4_exposure
    run_r_group(c("20_audit_stage5_domain_inputs.R", "21_build_stage5_analysis_domains.R",
                  "22_validate_stage5_domains.R", "23_verify_stage5_domain_freeze.R"))
  }, cue = tar_cue(mode = "always")),
  tar_target(stage6_mi, {
    stage5_domains
    run_r_group(c("24_build_stage6_covariates_mi.R", "24a_freeze_stage6_alias_amendment.R",
                  "25_verify_stage6_covariate_mi_freeze.R", "26_review_stage6_covariates_mi.R"))
  }, cue = tar_cue(mode = "always")),
  tar_target(stage7_primary, {
    stage6_mi
    run_r_group(c("27_fit_primary_fpc_survey_models.R", "28_validate_primary_fpc_models.R"))
  }, cue = tar_cue(mode = "always")),
  tar_target(stage8_selection, {
    stage7_primary
    run_r_group(c("29_build_selection_weights.R", "30_validate_selection_weights.R",
                  "30a_verify_selection_weight_freeze.R", "31_fit_selection_weighted_models.R",
                  "32_validate_selection_weighted_models.R"))
  }, cue = tar_cue(mode = "always")),
  tar_target(stage9_interactions, {
    stage8_selection
    run_r_group(c("33_fit_fpc_sex_interactions.R", "34_validate_fpc_sex_interactions.R"))
  }, cue = tar_cue(mode = "always")),
  tar_target(stage10_sensitivity, {
    stage9_interactions
    run_r_group(c("35_fit_logit_nonlinearity_sensitivities.R", "36_fit_influence_age_sensitivities.R",
                  "37_fit_cycle_covariate_sensitivities.R", "38_validate_remaining_fpc_sensitivities.R",
                  "39_stage5_gmm_multistart_candidates.R", "40_stage5_gmm_bootstrap.R",
                  "41_stage5_gmm_select_audit.R", "42_validate_stage5_gmm.R",
                  "43_stage5_gmm_figure.R", "44_stage5_gmm_report.R"))
  }, cue = tar_cue(mode = "always")),
  tar_target(stage11_gmm_dxa, {
    stage10_sensitivity
    run_r_group(c("45_verify_gmm_dxa_prerequisites.R", "46_fit_gmm_dxa_secondary.R",
                  "47_validate_gmm_dxa_secondary.R", "48_report_gmm_dxa_secondary.R",
                  "49_plot_gmm_dxa_secondary.R"))
  }, cue = tar_cue(mode = "always")),
  tar_target(stage12_accelerometer, {
    stage11_gmm_dxa
    run_py("50_build_accelerometer_sensitivity_curves.py", stage12_run_id)
    run_r("51_fit_accelerometer_sensitivity_models.R", stage12_run_id)
    run_r("52_validate_accelerometer_sensitivity.R", stage12_run_id)
    run_py("53_audit_transition_validity.py", stage12_run_id)
    run_r("54_report_accelerometer_sensitivity.R", stage12_run_id)
    run_r_group(c("55_fit_transform_smoothing_sensitivities.R", "56_validate_transform_smoothing_sensitivities.R",
                  "57_report_transform_smoothing_sensitivities.R"))
  }, cue = tar_cue(mode = "always")),
  tar_target(stage13_weekday_weekend, {
    stage12_accelerometer
    run_py("58_build_weekday_weekend_curves.py")
    run_r_group(c("59_fit_weekday_weekend_metrics.R", "60_validate_weekday_weekend_metrics.R",
                  "61_report_weekday_weekend_metrics.R"))
  }, cue = tar_cue(mode = "always")),
  tar_target(stage14_secondary, {
    stage13_weekday_weekend
    run_r_group(c("62_build_secondary_outcome_domains.R", "63_validate_secondary_outcome_domains.R",
                  "64_build_secondary_covariate_mi.R", "65_fit_secondary_primary_models.R",
                  "66_fit_secondary_sensitivities.R", "67_fit_secondary_selection_weighted.R",
                  "68_validate_secondary_models.R", "69_plot_secondary_outcomes.R", "70_report_secondary_outcomes.R"))
  }, cue = tar_cue(mode = "always")),
  tar_target(submission_assets, {
    stage14_secondary
    run_r_group(c("70a_refresh_submission_integration_contract.R", "71_build_table1_submission.R",
                  "72_build_figure3_submission.R", "73_validate_submission_integration.R",
                  "75_build_figure12_submission.R", "77_validate_figure12_submission.R",
                  "76_build_corrected_manuscript_text.R", "79_assemble_supplementary_S1_S8.R",
                  "80_validate_supplementary_manuscript.R"))
    run_py("78_audit_figure12_effective_exports.py")
  }, cue = tar_cue(mode = "always")),
  tar_target(reproducibility_final, {
    submission_assets
    run_r("81_finalize_reproducibility.R")
  }, cue = tar_cue(mode = "always"))
)
