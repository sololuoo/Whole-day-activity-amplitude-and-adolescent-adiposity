#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[[1L]] else ".", mustWork = TRUE)
suppressPackageStartupMessages({library(data.table); library(digest); library(jsonlite); library(yaml)})
source(file.path(root, "scripts", "supplementary_figure_utils.R"))
source(file.path(root, "scripts", "stage14_utils.R"))
stage14_gate(root)

figure_dir <- file.path(root, "figures", "manuscript_integration", "supplementary_figures_v3_ridreth3")
result_dir <- file.path(root, "results", "manuscript_integration", "supplementary_figures_v3_ridreth3")
source_dir <- file.path(result_dir, "source_data")
qa_dir <- file.path(result_dir, "qa")
dir.create(qa_dir, recursive = TRUE, showWarnings = FALSE)

manifest <- fread(file.path(result_dir, "supplementary_figure_manifest.csv"))
assert_true(nrow(manifest) == 28L, "Expected seven figures in four formats")
assert_true(setequal(unique(manifest$figure), paste0("S", 1:7)), "Figure set is not exactly S1-S7")
assert_true(setequal(unique(manifest$format), c("pdf", "svg", "tiff", "png")), "Required formats are incomplete")
assert_true(!anyDuplicated(manifest[, .(figure, format)]), "Duplicate figure-format rows")
figure_paths <- file.path(figure_dir, paste0(manifest$stem, ".", manifest$format))
assert_true(all(file.exists(figure_paths)), "A declared figure file is missing")
assert_true(identical(unname(vapply(figure_paths, sha256_file, character(1))), unname(manifest$sha256)), "Figure hash mismatch")

source_manifest <- fread(file.path(result_dir, "supplementary_source_manifest.csv"))
source_paths <- file.path(result_dir, source_manifest$relative_path)
assert_true(all(file.exists(source_paths)), "A declared source-data file is missing")
assert_true(identical(unname(vapply(source_paths, sha256_file, character(1))), unname(source_manifest$sha256)), "Source-data hash mismatch")

s1_flow <- fread(file.path(source_dir, "Figure_S1_domain_flow.csv"))
s1_avail <- fread(file.path(source_dir, "Figure_S1_outcome_availability.csv"))
assert_true(nrow(s1_flow) == 6L && all(s1_flow$n > 0), "S1 flow is incomplete")
assert_true(nrow(s1_avail) == 3L && all(s1_avail$weighted_available_pct >= 0 & s1_avail$weighted_available_pct <= 100), "S1 availability is invalid")

s2 <- fread(file.path(source_dir, "Figure_S2_source_data.csv"))
assert_true(nrow(s2) == 12L && all(s2$n_model > 0), "S2 estimate/sample coverage is incomplete")
assert_true(all(s2[outcome %in% c("bmiz", "whtr")]$reference == 0) && all(s2[outcome == "obesity"]$reference == 1), "S2 reference scales are incorrect")
assert_interval(s2, label = "S2 intervals")

s3_ari <- fread(file.path(source_dir, "Figure_S3_ari_distribution.csv"))
s3_global <- fread(file.path(source_dir, "Figure_S3_global_tests.csv"))
assert_true(nrow(s3_ari) == 200L && all(s3_ari$candidate_key == "3_VVE") && all(s3_ari$ari >= 0 & s3_ari$ari <= 1), "S3 ARI distribution is invalid")
assert_true(all(is.finite(s3_global$p_holm)) && all(s3_global$p_holm >= 0 & s3_global$p_holm <= 1), "S3 Holm P values are invalid")

s4 <- fread(file.path(source_dir, "Figure_S4_joint_interaction_tests.csv"))
assert_true(nrow(s4) == 5L && all(s4$numerator_df == 4L), "S4 joint interaction tests are incomplete")
assert_true(all(is.finite(s4$p_adjusted)) && all(s4$p_adjusted >= 0 & s4$p_adjusted <= 1), "S4 adjusted P values are invalid")

s5_est <- fread(file.path(source_dir, "Figure_S5_primary_fpc1_scenarios.csv"))
s5_joint <- fread(file.path(source_dir, "Figure_S5_primary_joint_tests.csv"))
for (token in c("minimum_days_3", "log1p_basis_9", "selection_weighted_complete_case")) {
  assert_true(any(s5_est$analysis == token), paste("S5 required scenario missing:", token))
}
assert_true(all(is.finite(s5_joint$p_adjusted)) && all(s5_joint$p_adjusted >= 0 & s5_joint$p_adjusted <= 1), "S5 adjusted joint P values are invalid")

s6 <- fread(file.path(source_dir, "Figure_S6_gate_status.csv"))
assert_true(all(s6$status == "REVIEW_REQUIRED"), "S6 must retain REVIEW_REQUIRED")
assert_true(any(!s6$gate_pass), "S6 must disclose failed scientific stability gates")
assert_true(all(s6$withheld_metric == "delta_peak_time_h"), "S6 withheld metric changed")

s7 <- fread(file.path(source_dir, "Figure_S7_curve_data.csv"))
assert_true(nrow(unique(s7[, .(outcome, term)])) == 12L, "S7 lacks one or more outcome-fPC panels")
assert_true(all(s7$fpc_value >= s7$score_lower & s7$fpc_value <= s7$score_upper), "S7 exceeds declared score range")
assert_true(all(is.finite(s7$nonlinearity_p_fdr_bh)) && all(s7$nonlinearity_p_fdr_bh >= 0 & s7$nonlinearity_p_fdr_bh <= 1), "S7 nonlinearity metadata are invalid")
assert_interval(s7, estimate = "predicted", label = "S7 curve intervals")
assert_true(all(s7[outcome == "obesity"]$predicted >= 0 & s7[outcome == "obesity"]$predicted <= 1), "S7 obesity predictions leave [0,1]")

checks <- data.table(
  check = c("figure_set", "four_formats", "figure_hashes", "source_hashes", "S1_domains", "S2_effect_scales", "S3_classification_uncertainty", "S4_joint_interactions", "S5_sensitivity_coverage", "S6_failure_disclosure", "S7_nonlinear_curves"),
  pass = TRUE,
  detail = c("S1-S7", "PDF/SVG/TIFF/PNG", "SHA-256 identity", "SHA-256 identity", "6 flow stages; 3 availability domains", "12 estimates with correct references", "200 successful 3-VVE PSU bootstraps", "5 four-df tests", "3-day/log1p/IPW present", "REVIEW_REQUIRED; delta_peak_time_h withheld", "12 natural-spline marginal curves")
)
fwrite(checks, file.path(qa_dir, "scientific_validation_checks.csv"))
write_json(list(status = "PASS", validated_at_utc = format(Sys.time(), tz = "UTC", usetz = TRUE), checks = nrow(checks), font_floor_pt_pending_external_audit = 7), file.path(qa_dir, "scientific_validation.json"), auto_unbox = TRUE, pretty = TRUE)
cat("SUPPLEMENTARY_FIGURES_V3_VALIDATION_PASS\n")
