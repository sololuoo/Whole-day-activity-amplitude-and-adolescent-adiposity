#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[[1]] else ".", mustWork = TRUE)
source(file.path(root, "scripts", "stage4_utils.R"))
suppressPackageStartupMessages(library(yaml))

freeze_path <- file.path(root, "config", "exposure_freeze.yml")
if (!file.exists(freeze_path)) stop("Exposure freeze gate failed: freeze file is absent")
fr <- read_yaml(freeze_path)
if (!identical(fr$freeze_status, "FROZEN_OUTCOME_BLIND")) stop("Exposure freeze gate failed: invalid status")

paths <- c(
  stage3_curve = file.path(root, "data_derived", "curve_stage3", "pax_person_curve_matrix.rds"),
  fpca_objects = file.path(root, "data_derived", "stage4_exposure", "stage4_fpca_objects.rds"),
  fpca_scores = file.path(root, "data_derived", "stage4_exposure", "fpca_scores.csv"),
  gmm_objects = file.path(root, "data_derived", "stage4_exposure", "stage4_gmm_objects.rds"),
  gmm_assignments = file.path(root, "data_derived", "stage4_exposure", "gmm_profile_assignments_frozen.csv")
)
if (!all(file.exists(paths))) stop("Exposure freeze gate failed: one or more exposure files are absent")
observed <- vapply(paths, sha256_file, character(1))
expected <- unlist(fr$integrity$sha256, use.names = TRUE)
expected <- expected[names(paths)]
if (!identical(unname(observed), unname(expected))) {
  bad <- names(paths)[observed != expected]
  stop("Exposure freeze gate failed: SHA-256 mismatch in ", paste(bad, collapse = ", "))
}
cat("EXPOSURE_FREEZE_GATE_PASS\n")
