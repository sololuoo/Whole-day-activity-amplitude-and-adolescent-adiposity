#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[[1]] else ".", mustWork = TRUE)
source(file.path(root, "scripts", "stage4_utils.R"))
suppressPackageStartupMessages(library(yaml))

# The Stage 4 exposure freeze remains upstream of the Stage 5 domain gate.
g <- system2("Rscript", c(file.path(root, "scripts", "19_verify_exposure_freeze.R"), root),
             stdout = TRUE, stderr = TRUE)
if (!any(grepl("EXPOSURE_FREEZE_GATE_PASS", g, fixed = TRUE))) stop("Stage 4 exposure freeze gate failed")

manifest_path <- file.path(root, "results", "qc", "stage5_domains", "stage5_domain_manifest.yml")
if (!file.exists(manifest_path)) stop("Stage 5 domain manifest is absent")
m <- read_yaml(manifest_path)
if (!identical(m$status, "PASS") || !identical(m$regression_models_fitted, FALSE)) {
  stop("Stage 5 domain manifest status is invalid")
}
paths <- c(
  analysis_frame = file.path(root, "data_derived", "stage5_domains", "mec_stage5_analysis_frame.rds"),
  full_design = file.path(root, "data_derived", "stage5_domains", "mec_stage5_full_design.rds"),
  domain_designs = file.path(root, "data_derived", "stage5_domains", "stage5_domain_designs.rds")
)
if (!all(file.exists(paths))) stop("One or more Stage 5 derived files are absent")
observed <- vapply(paths, sha256_file, character(1))
expected <- unlist(m$derived_output_sha256, use.names = TRUE)[names(paths)]
if (!identical(unname(observed), unname(expected))) {
  stop("Stage 5 domain SHA-256 mismatch: ", paste(names(paths)[observed != expected], collapse = ", "))
}
cat("STAGE5_DOMAIN_FREEZE_GATE_PASS\n")
