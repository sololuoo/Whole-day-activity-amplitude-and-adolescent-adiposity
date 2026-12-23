#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[[1]] else ".", mustWork = TRUE)
source(file.path(root, "scripts", "stage4_utils.R"))
options(stringsAsFactors = FALSE, warn = 1, survey.lonely.psu = "adjust")
suppressPackageStartupMessages({
  library(data.table)
  library(yaml)
  library(jsonlite)
})

fail <- function(...) stop(paste0(...), call. = FALSE)
assert_true <- function(ok, message) if (!isTRUE(ok)) fail(message)
assert_equal_num <- function(x, y, label, tol = 1e-12) {
  if (length(x) != length(y) || any(!is.finite(x)) || any(!is.finite(y)) ||
      any(abs(x - y) > tol)) fail(label, " mismatch")
}

contract_path <- file.path(root, "config", "submission_integration_contract_v1.yml")
assert_true(file.exists(contract_path), paste0("CONTRACT_MISSING: ", contract_path))
ct <- read_yaml(contract_path)

gate_specs <- list(
  c("19_verify_exposure_freeze.R", "EXPOSURE_FREEZE_GATE_PASS"),
  c("25_verify_stage6_covariate_mi_freeze.R", "STAGE6_COVARIATE_MI_FREEZE_GATE_PASS")
)
for (g in gate_specs) {
  z <- system2("Rscript", c(file.path(root, "scripts", g[[1]]), root), stdout = TRUE, stderr = TRUE)
  assert_true(any(grepl(g[[2]], z, fixed = TRUE)), paste0("REQUIRED_FREEZE_GATE_FAILED: ", g[[1]]))
}

for (rel in names(ct$input_sha256)) {
  path <- file.path(root, rel)
  assert_true(file.exists(path), paste0("FROZEN_INPUT_MISSING: ", rel))
  actual <- sha256_file(path)
  expected <- as.character(ct$input_sha256[[rel]])
  assert_true(identical(actual, expected), paste0("FROZEN_HASH_MISMATCH: ", rel))
}

missing_outputs <- unlist(ct$outputs)[!file.exists(file.path(root, unlist(ct$outputs)))]
if (length(missing_outputs)) {
  fail("EXPECTED_OUTPUT_MISSING: ", paste(missing_outputs, collapse = "; "))
}

frame <- as.data.table(readRDS(file.path(root, "data_derived", "stage6_covariates_mi", "mec_stage6_encoded_frame.rds")))
assert_true(nrow(frame) == as.integer(ct$expected$full_mec_n), "FULL_MEC_N_MISMATCH")
exposure <- frame[exposure_eligible %in% TRUE]
assert_true(nrow(exposure) == as.integer(ct$expected$exposure_n), "EXPOSURE_N_MISMATCH")
profile_counts <- table(exposure$profile_label)
for (nm in names(ct$expected$profile_counts)) {
  assert_true(unname(profile_counts[[nm]]) == as.integer(ct$expected$profile_counts[[nm]]),
              paste0("PROFILE_COUNT_MISMATCH: ", nm))
}
assert_true(sum(exposure$domain_total_fat %in% TRUE) == as.integer(ct$expected$outcome_domains$total_fat),
            "TOTAL_FAT_DOMAIN_N_MISMATCH")
assert_true(sum(exposure$domain_trunk_fat %in% TRUE) == as.integer(ct$expected$outcome_domains$trunk_fat),
            "TRUNK_FAT_DOMAIN_N_MISMATCH")

outdir <- file.path(root, "results", "manuscript_integration", "v1")
t1 <- fread(file.path(outdir, "table1_weighted_characteristics.csv"))
t1s <- fread(file.path(outdir, "table1_weighted_characteristics_source.csv"))
assert_true(!any(grepl("(^p$|p_value|pvalue|significance)", names(t1), ignore.case = TRUE)),
            "TABLE1_CONTAINS_P_VALUE_COLUMN")
assert_true(!any(grepl("(^p$|p_value|pvalue|significance)", names(t1s), ignore.case = TRUE)),
            "TABLE1_SOURCE_CONTAINS_P_VALUE_COLUMN")
required_t1_source <- c("panel", "row_order", "characteristic", "level", "statistic", "group",
                        "group_label", "n_group", "n_nonmissing", "n_numerator", "estimate", "se",
                        "formatted", "denominator_definition")
assert_true(all(required_t1_source %in% names(t1s)), "TABLE1_SOURCE_SCHEMA_MISMATCH")
assert_true(setequal(unique(t1s$group), c("overall", names(ct$expected$profile_counts))),
            "TABLE1_GROUP_SET_MISMATCH")
group_n <- unique(t1s[, .(group, n_group)])
expected_group_n <- c(overall = as.integer(ct$expected$exposure_n),
                      vapply(ct$expected$profile_counts, as.integer, integer(1)))
assert_true(nrow(group_n) == 4L, "TABLE1_GROUP_N_NOT_UNIQUE")
for (nm in names(expected_group_n)) {
  assert_true(group_n[group == nm, n_group] == expected_group_n[[nm]], paste0("TABLE1_GROUP_N_MISMATCH: ", nm))
}
domain_rows <- t1s[statistic == "availability_n_weighted_percent" & group == "overall"]
assert_true(domain_rows[characteristic == "Total fat outcome available", n_numerator] ==
              as.integer(ct$expected$outcome_domains$total_fat), "TABLE1_TOTAL_FAT_DENOMINATOR_MISMATCH")
assert_true(domain_rows[characteristic == "Trunk fat outcome available", n_numerator] ==
              as.integer(ct$expected$outcome_domains$trunk_fat), "TABLE1_TRUNK_FAT_DENOMINATOR_MISMATCH")

figs <- fread(file.path(outdir, "figure3_source_data.csv"))
required_fig <- c("panel", "analysis", "outcome", "fpc", "sex", "estimate", "se", "lower_95",
                  "upper_95", "p_raw", "p_adjusted", "p_adjustment", "joint_p_raw", "joint_p_holm",
                  "n_domain", "n_model")
assert_true(all(required_fig %in% names(figs)), "FIGURE3_SOURCE_SCHEMA_MISMATCH")

primary_ref <- fread(file.path(root, "results", "tables", "table2_primary_fpca_models.csv"))[
  analysis == "complete_case_primary"]
primary_joint <- fread(file.path(root, "results", "tables", "table2_primary_fpca_joint_tests.csv"))[
  analysis == "complete_case_primary"]
primary_got <- figs[panel == "a"]
assert_true(nrow(primary_got) == 8L, "FIGURE3_PANEL_A_ROW_COUNT_MISMATCH")
setkey(primary_ref, outcome, term)
setkey(primary_got, outcome, fpc)
primary_cmp <- primary_ref[primary_got]
for (nm in c("estimate", "se", "lower_95", "upper_95", "p_raw")) {
  assert_equal_num(primary_cmp[[nm]], primary_cmp[[paste0("i.", nm)]], paste0("FIGURE3_PANEL_A_", nm))
}
assert_equal_num(primary_cmp$p_fdr_bh, primary_cmp$p_adjusted, "FIGURE3_PANEL_A_FDR")
joint_cmp <- primary_joint[match(primary_got$outcome, outcome)]
assert_equal_num(joint_cmp$p_raw, primary_got$joint_p_raw, "FIGURE3_PANEL_A_JOINT_RAW")
assert_equal_num(joint_cmp$p_holm, primary_got$joint_p_holm, "FIGURE3_PANEL_A_JOINT_HOLM")

sex_ref <- fread(file.path(root, "results", "tables", "sex_marginal_slopes.csv"))[
  analysis == "complete_case_primary_interaction"]
sex_joint <- fread(file.path(root, "results", "tables", "sex_interaction_joint_tests.csv"))[
  analysis == "complete_case_primary_interaction"]
sex_got <- figs[panel == "b"]
assert_true(nrow(sex_got) == 16L, "FIGURE3_PANEL_B_ROW_COUNT_MISMATCH")
setkey(sex_ref, outcome, fpc, sex)
setkey(sex_got, outcome, fpc, sex)
sex_cmp <- sex_ref[sex_got]
for (nm in c("estimate", "se", "lower_95", "upper_95", "p_raw")) {
  assert_equal_num(sex_cmp[[nm]], sex_cmp[[paste0("i.", nm)]], paste0("FIGURE3_PANEL_B_", nm))
}
assert_equal_num(sex_cmp$p_fdr_bh, sex_cmp$p_adjusted, "FIGURE3_PANEL_B_FDR")
sex_joint_cmp <- sex_joint[match(sex_got$outcome, outcome)]
assert_equal_num(sex_joint_cmp$p_raw, sex_got$joint_p_raw, "FIGURE3_PANEL_B_JOINT_RAW")
assert_equal_num(sex_joint_cmp$p_holm, sex_got$joint_p_holm, "FIGURE3_PANEL_B_JOINT_HOLM")

placement <- read_yaml(file.path(outdir, "gmm_table3_placement.yml"))
assert_true(identical(placement$decision, "supplementary"), "GMM_TABLE3_PLACEMENT_NOT_SUPPLEMENTARY")
assert_true(isTRUE(placement$main_text_removed), "GMM_TABLE3_MAIN_TEXT_FLAG_NOT_REMOVED")
assert_true(identical(placement$final_numbering, "deferred_to_global_S1_S8_assembly"),
            "GMM_TABLE3_NUMBERING_NOT_DEFERRED")

fig_paths <- file.path(root, "figures", "manuscript_integration", "v1",
                       paste0("figure3_primary_fpc_dxa.", c("pdf", "svg", "png", "tiff")))
assert_true(all(file.info(fig_paths)$size > 1000), "FIGURE3_EXPORT_EMPTY_OR_TOO_SMALL")
svg_text <- paste(readLines(fig_paths[[2]], warn = FALSE), collapse = "\n")
assert_true(grepl("<text|<use", svg_text), "FIGURE3_SVG_HAS_NO_TEXT_OR_GLYPH_REFERENCES")

qa_dir <- file.path(root, "results", "qc", "submission_integration", "v1")
dir.create(qa_dir, recursive = TRUE, showWarnings = FALSE)
qa_path <- file.path(qa_dir, "submission_integration_validation.json")
validated_at <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
if (file.exists(qa_path)) {
  previous_qa <- tryCatch(read_json(qa_path, simplifyVector = TRUE), error = function(e) NULL)
  if (!is.null(previous_qa$validated_at) && nzchar(previous_qa$validated_at)) {
    validated_at <- previous_qa$validated_at
  }
}
outputs <- unlist(ct$outputs)
qa <- list(
  status = "PASS",
  validated_at = validated_at,
  branch = ct$branch,
  frozen_hash_guard = "PASS",
  exposure_freeze_gate = "PASS",
  stage6_freeze_gate = "PASS",
  table1 = list(no_p_values = TRUE, exposure_n = nrow(exposure), outcome_specific_denominators = "PASS"),
  figure3 = list(primary_reconstruction = "PASS", sex_reconstruction = "PASS", vector_and_preview_exports = "PASS"),
  gmm_table3 = "supplementary",
  output_sha256 = as.list(setNames(vapply(file.path(root, outputs), sha256_file, character(1)), outputs))
)
write_json(qa, qa_path, auto_unbox = TRUE, pretty = TRUE)
cat("SUBMISSION_INTEGRATION_VALIDATION_PASS\n")
