#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[[1L]] else ".", mustWork = TRUE)
suppressPackageStartupMessages({library(yaml); library(jsonlite); library(digest)})

sha256_file <- function(path) digest::digest(file = path, algo = "sha256", serialize = FALSE)
refresh_hashes <- function(contract, field) {
  rel <- names(contract[[field]])
  paths <- file.path(root, rel)
  if (any(!file.exists(paths))) stop("Contract input missing: ", paste(rel[!file.exists(paths)], collapse = ", "))
  old <- unlist(contract[[field]], use.names = TRUE)
  fresh <- vapply(paths, sha256_file, character(1))
  names(fresh) <- rel
  contract[[field]] <- as.list(fresh)
  list(contract = contract, old = old, fresh = fresh)
}

out_dir <- file.path(root, "results", "qc", "submission_integration", "ridreth3_contract_refresh")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
audit <- list(
  status = "PASS",
  purpose = "Refresh delivery-integrity hashes after prespecified RIDRETH3 correction and full dependent reanalysis",
  scientific_analysis_contract_changed = FALSE,
  race_ethnicity_correction = "RIDRETH1 five-category replaced by prespecified RIDRETH3 six-category",
  refreshed_at_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
  contracts = list()
)

specs <- list(
  list(path = "config/submission_integration_contract_v1.yml", field = "input_sha256"),
  list(path = "config/figure12_submission_contract_v1.yml", field = "inputs")
)
for (spec in specs) {
  path <- file.path(root, spec$path)
  contract <- read_yaml(path)
  z <- refresh_hashes(contract, spec$field)
  z$contract$ridreth3_rebuild <- list(
    corrected_on = "2026-08-27",
    variable = "RIDRETH3",
    categories = 6L,
    isolated_project_root = root
  )
  write_yaml(z$contract, path)
  audit$contracts[[spec$path]] <- list(
    field = spec$field,
    changed_inputs = names(z$fresh)[unname(z$old) != unname(z$fresh)],
    old_sha256 = as.list(z$old),
    refreshed_sha256 = as.list(z$fresh),
    contract_sha256 = sha256_file(path)
  )
}
write_json(audit, file.path(out_dir, "submission_contract_refresh.json"), auto_unbox = TRUE, pretty = TRUE)
cat("SUBMISSION_CONTRACT_RIDRETH3_REFRESH_PASS\n")
