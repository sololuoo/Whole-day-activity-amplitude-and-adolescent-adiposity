#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[[1]] else ".", mustWork = TRUE)

required_scripts <- file.path(root, "scripts", c(
  "supplementary_figure_utils.R",
  "79a_build_supplementary_figures_S1_S7.R",
  "79b_validate_supplementary_figures_S1_S7.R"
))
stopifnot(all(file.exists(required_scripts)))

result_root <- file.path(root, "results", "manuscript_integration", "supplementary_figures_v3_ridreth3")
manifest_path <- file.path(result_root, "supplementary_figure_manifest.csv")
stopifnot(file.exists(manifest_path))

suppressPackageStartupMessages(library(data.table))
manifest <- fread(manifest_path)
stopifnot(
  setequal(unique(manifest$figure), paste0("S", 1:7)),
  setequal(unique(manifest$format), c("pdf", "svg", "tiff", "png")),
  all(nzchar(manifest$sha256)),
  !anyDuplicated(manifest[, .(figure, format)])
)

s2 <- fread(file.path(result_root, "source_data", "Figure_S2_source_data.csv"))
stopifnot(nrow(s2) == 12L)
stopifnot(all(s2$reference[s2$outcome %in% c("bmiz", "whtr")] == 0))
stopifnot(all(s2$reference[s2$outcome == "obesity"] == 1))
stopifnot(all(s2$lower_95 <= s2$estimate & s2$estimate <= s2$upper_95))

s3_ari <- fread(file.path(result_root, "source_data", "Figure_S3_ari_distribution.csv"))
stopifnot(all(s3_ari$ari >= 0 & s3_ari$ari <= 1), all(s3_ari$candidate_key == "3_VVE"))

s4_tests <- fread(file.path(result_root, "source_data", "Figure_S4_joint_interaction_tests.csv"))
stopifnot(all(s4_tests$numerator_df == 4), all(is.finite(s4_tests$p_adjusted)))

s6 <- fread(file.path(result_root, "source_data", "Figure_S6_gate_status.csv"))
stopifnot(unique(s6$status) == "REVIEW_REQUIRED")
stopifnot(any(!s6$gate_pass), all(s6$withheld_metric == "delta_peak_time_h"))

s7 <- fread(file.path(result_root, "source_data", "Figure_S7_curve_data.csv"))
stopifnot(nrow(unique(s7[, .(outcome, term)])) == 12L)
stopifnot(all(s7$lower_95 <= s7$predicted & s7$predicted <= s7$upper_95))

cat("SUPPLEMENTARY_FIGURES_V3_SCIENCE_TEST_PASS\n")
