#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[[1]] else ".", mustWork = TRUE)
source(file.path(root, "scripts", "stage4_utils.R"))
suppressPackageStartupMessages(library(yaml))
run_gate <- function(script, token) {
  z <- system2("Rscript", c(file.path(root, "scripts", script), root), stdout = TRUE, stderr = TRUE)
  if (!any(grepl(token, z, fixed = TRUE))) stop("Required gate failed: ", script)
}
run_gate("19_verify_exposure_freeze.R", "EXPOSURE_FREEZE_GATE_PASS")
run_gate("23_verify_stage5_domain_freeze.R", "STAGE5_DOMAIN_FREEZE_GATE_PASS")
contract <- file.path(root, "config", "stage6_covariate_mi_contract_2026-08-27.yml")
manifest_path <- file.path(root, "results", "qc", "stage6_covariates_mi", "stage6_covariate_mi_manifest.yml")
if (!file.exists(contract) || !file.exists(manifest_path)) stop("Stage 6 contract or manifest absent")
m <- read_yaml(manifest_path)
if (!identical(m$status, "PASS") || !identical(m$regression_models_fitted, FALSE)) stop("Stage 6 pre-model status invalid")
if (!identical(sha256_file(contract), m$contract_sha256)) stop("Stage 6 contract SHA-256 mismatch")
amendment <- file.path(root,"config","stage6_mi_predictor_alias_amendment_2026-08-14.md")
if(!file.exists(amendment) || !identical(sha256_file(amendment),m$predictor_alias_amendment_sha256)) stop("Stage 6 predictor-alias amendment mismatch")
if(!identical(m$predictor_alias_event_count,6400L)) stop("Unexpected Stage 6 predictor-alias event count")
paths <- c(encoded_frame = file.path(root, "data_derived", "stage6_covariates_mi", "mec_stage6_encoded_frame.rds"),
           mi_total_fat = file.path(root, "data_derived", "stage6_covariates_mi", "mi_total_fat.rds"),
           mi_trunk_fat = file.path(root, "data_derived", "stage6_covariates_mi", "mi_trunk_fat.rds"))
if (!all(file.exists(paths))) stop("Stage 6 derived object absent")
observed <- vapply(paths, sha256_file, character(1))
expected <- unlist(m$output_sha256, use.names = TRUE)[names(paths)]
if (!identical(unname(observed), unname(expected))) stop("Stage 6 derived SHA-256 mismatch")
cat("STAGE6_COVARIATE_MI_FREEZE_GATE_PASS\n")
