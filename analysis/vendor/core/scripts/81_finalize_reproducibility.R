#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[[1L]] else ".", mustWork = TRUE)
suppressPackageStartupMessages({library(data.table); library(yaml); library(jsonlite); library(digest)})

sha256_file <- function(path) digest::digest(file = path, algo = "sha256", serialize = FALSE)
assert <- function(ok, message) if (!isTRUE(ok)) stop(message, call. = FALSE)
gate <- function(script, token, extra = character()) {
  rscript <- file.path(R.home("bin"), "Rscript")
  z <- system2(rscript, c(file.path(root, "scripts", script), root, extra), stdout = TRUE, stderr = TRUE)
  assert(is.null(attr(z, "status")) && any(grepl(token, z, fixed = TRUE)),
         paste("Gate failed", script, paste(z, collapse = " | ")))
}

gate("19_verify_exposure_freeze.R", "EXPOSURE_FREEZE_GATE_PASS")
gate("23_verify_stage5_domain_freeze.R", "STAGE5_DOMAIN_FREEZE_GATE_PASS")
gate("25_verify_stage6_covariate_mi_freeze.R", "STAGE6_COVARIATE_MI_FREEZE_GATE_PASS")
gate("28_validate_primary_fpc_models.R", "STAGE7_INDEPENDENT_VALIDATION_PASS")
gate("30a_verify_selection_weight_freeze.R", "STAGE8_SELECTION_WEIGHT_FREEZE_GATE_PASS")
gate("73_validate_submission_integration.R", "SUBMISSION_INTEGRATION_VALIDATION_PASS")
gate("77_validate_figure12_submission.R", "FIGURE12_SUBMISSION_VALIDATION_PASS")
gate("79b_validate_supplementary_figures_S1_S7.R", "SUPPLEMENTARY_FIGURES_V3_VALIDATION_PASS")
gate("80_validate_supplementary_manuscript.R", "SUPPLEMENTARY_MANUSCRIPT_VALIDATION_PASS")

frame <- as.data.table(readRDS(file.path(root, "data_derived", "stage6_covariates_mi", "mec_stage6_encoded_frame.rds")))
assert("RIDRETH3" %in% names(frame), "RIDRETH3 absent from corrected Stage 6 frame")
assert(!"RIDRETH1" %in% names(frame), "RIDRETH1 remains in corrected Stage 6 frame")
expected_labels <- c("Mexican American", "Other Hispanic", "Non-Hispanic White",
                     "Non-Hispanic Black", "Non-Hispanic Asian", "Other or multiracial")
assert(setequal(levels(frame$race_f), expected_labels), "Corrected race_f category set is not canonical")
assert(identical(levels(frame$race_f)[1L], "Non-Hispanic White"), "Corrected race_f model reference is not Non-Hispanic White")

table1 <- fread(file.path(root, "results", "manuscript_integration", "v1", "table1_weighted_characteristics_source.csv"))
assert(any(table1$level == "Non-Hispanic Asian"), "Table 1 does not expose Non-Hispanic Asian")
table2 <- fread(file.path(root, "results", "tables", "table2_primary_fpca_models.csv"))
assert(nrow(table2[analysis == "complete_case_primary"]) == 8L, "Table 2 primary rows incomplete")
assert(all(table2[analysis == "complete_case_primary"]$residual_df == 9L), "Corrected residual df is not 9")

main_figures <- c(
  "figures/manuscript_integration/figure12_v1/Figure_1_fpca_exposure_construction.pdf",
  "figures/manuscript_integration/figure12_v1/Figure_2_gmm_profile_translation.pdf",
  "figures/manuscript_integration/v1/figure3_primary_fpc_dxa.pdf"
)
assert(all(file.exists(file.path(root, main_figures))), "Figure 1, Figure 2 or Figure 3 missing")

supplement_root <- file.path(root, "results", "manuscript_integration", "supplementary_v3_ridreth3")
assert(all(dir.exists(file.path(supplement_root, paste0("S", 1:8)))), "S1-S8 directories incomplete")
figure_result_root <- file.path(root, "results", "manuscript_integration", "supplementary_figures_v3_ridreth3")
figure_manifest <- fread(file.path(figure_result_root, "supplementary_figure_manifest.csv"))
assert(nrow(figure_manifest) == 28L && setequal(unique(figure_manifest$figure), paste0("S",1:7)), "Supplementary Figure S1-S7 manifest incomplete")
effective <- jsonlite::fromJSON(file.path(figure_result_root, "qa", "effective_export_audit.json"))
assert(identical(effective$status, "PASS") && effective$font_floor_pt >= 7, "Supplementary figure 7-pt export audit failed")
manuscript <- file.path(root, "results", "manuscript_integration", "manuscript_text_v3_ridreth3", "abstract_results_crossrefs_draft.md")
assert(file.exists(manuscript), "Corrected manuscript text missing")
draft <- paste(readLines(manuscript, warn = FALSE), collapse = "\n")
for (token in c("RIDRETH3", "Non-Hispanic Asian", "Table 1", "Table 2", "Fig. 3", "Supplementary Table S8", "cross-sectional")) {
  assert(grepl(token, draft, fixed = TRUE), paste("Corrected manuscript token missing", token))
}

active_model_scripts <- c(
  "01_raw_data_audit.R", "02_build_mec_frame.R", "21_build_stage5_analysis_domains.R",
  "22_validate_stage5_domains.R", "24_build_stage6_covariates_mi.R",
  "27_fit_primary_fpc_survey_models.R", "29_build_selection_weights.R",
  "31_fit_selection_weighted_models.R", "33_fit_fpc_sex_interactions.R",
  "67_fit_secondary_selection_weighted.R", "stage10_sensitivity_utils.R",
  "stage11_gmm_dxa_utils.R", "stage14_utils.R"
)
active <- file.path(root, "scripts", active_model_scripts)
ridreth1_hits <- active[vapply(active, function(path) any(grepl("RIDRETH1", readLines(path, warn = FALSE), fixed = TRUE)), logical(1))]
assert(!length(ridreth1_hits), paste("Active source still uses RIDRETH1", paste(basename(ridreth1_hits), collapse = ", ")))

writeLines(capture.output(sessionInfo()), file.path(root, "results", "sessionInfo.txt"))
conda_explicit <- system2("conda", c("list", "--explicit", "-n", "hum_Database"), stdout = TRUE, stderr = TRUE)
writeLines(conda_explicit, file.path(root, "results", "hum_Database_final.explicit.txt"))

delivery_roots <- c(
  "results/tables",
  "results/manuscript_integration",
  "figures/manuscript_integration"
)
files <- unlist(lapply(file.path(root, delivery_roots), function(path) {
  if (!dir.exists(path)) return(character())
  list.files(path, recursive = TRUE, full.names = TRUE)
}), use.names = FALSE)
files <- files[file.info(files)$isdir %in% FALSE]
relative <- substring(normalizePath(files, winslash = "/"), nchar(normalizePath(root, winslash = "/")) + 2L)
hashes <- data.table(
  relative_path = relative,
  bytes = as.numeric(file.info(files)$size),
  sha256 = vapply(files, sha256_file, character(1))
)
setorder(hashes, relative_path)
fwrite(hashes, file.path(root, "results", "reproducibility_file_hashes.csv"))

git_commit <- system2("git", c("-C", root, "rev-parse", "HEAD"), stdout = TRUE)
git_branch <- system2("git", c("-C", root, "branch", "--show-current"), stdout = TRUE)
primary <- table2[analysis == "complete_case_primary" & term == "fpc_svy_z1"]
manifest <- list(
  status = "PASS",
  generated_at_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
  project_root = root,
  isolated_run = TRUE,
  git_branch = git_branch,
  source_commit = git_commit,
  race_ethnicity = list(variable = "RIDRETH3", categories = 6L,
                        labels = as.list(expected_labels), reference = "Non-Hispanic White"),
  sample = list(full_mec_n = nrow(frame), exposure_n = sum(frame$exposure_eligible %in% TRUE)),
  primary_fpc1 = lapply(seq_len(nrow(primary)), function(i) list(
    outcome = primary$outcome[[i]], estimate = primary$estimate[[i]],
    lower_95 = primary$lower_95[[i]], upper_95 = primary$upper_95[[i]],
    p_fdr_bh = primary$p_fdr_bh[[i]], residual_df = primary$residual_df[[i]]
  )),
  submission_chain = list(tables = c("Table 1", "Table 2"),
                          figures = c("Figure 1", "Figure 2", "Figure 3"),
                          supplementary_tables = paste0("S",1:8),
                          supplementary_figures = paste0("S",1:7)),
  validation = list(freeze_gates = "PASS", submission_integration = "PASS",
                    figure_exports = "PASS", supplementary = "PASS"),
  hashed_delivery_files = nrow(hashes),
  hash_manifest = "results/reproducibility_file_hashes.csv",
  session_info = "results/sessionInfo.txt",
  conda_explicit = "results/hum_Database_final.explicit.txt"
)
write_yaml(manifest, file.path(root, "results", "reproducibility_manifest.yml"))
cat("RIDRETH3_REPRODUCIBILITY_FINALIZATION_PASS\n")
