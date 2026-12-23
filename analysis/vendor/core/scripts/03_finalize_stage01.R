#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, warn = 1)
suppressPackageStartupMessages({
  library(data.table)
  library(yaml)
  library(digest)
})

args <- commandArgs(trailingOnly = TRUE)
project_dir <- if (length(args)) normalizePath(args[[1]], mustWork = TRUE) else normalizePath(getwd(), mustWork = TRUE)

required <- c(
  "results/qc/environment_check.csv",
  "results/qc/raw_data_audit_summary.yml",
  "results/qc/mec_frame_summary.yml",
  "results/qc/stage01_independent_validation.csv",
  "data_derived/mec_full_frame.rds",
  "data_derived/mec_full_survey_design.rds",
  "data_derived/mec_adolescent_domain_design.rds",
  "metadata/raw_file_manifest_sha256.csv",
  "metadata/hum_Database.explicit.txt"
)
paths <- file.path(project_dir, required)
if (!all(file.exists(paths))) stop("Finalization missing: ", paste(required[!file.exists(paths)], collapse = ", "), call. = FALSE)

stage0 <- yaml::read_yaml(file.path(project_dir, "results/qc/raw_data_audit_summary.yml"))
stage1 <- yaml::read_yaml(file.path(project_dir, "results/qc/mec_frame_summary.yml"))
validation <- fread(file.path(project_dir, "results/qc/stage01_independent_validation.csv"))
if (!identical(stage0$status, "PASS") || !identical(stage1$status, "PASS") || !all(validation$pass)) {
  stop("Cannot finalize: one or more stage gates are not PASS", call. = FALSE)
}

artifact_manifest <- data.table(
  relative_path = required,
  size_bytes = file.info(paths)$size,
  sha256 = vapply(paths, digest::digest, character(1), file = TRUE, algo = "sha256", serialize = FALSE)
)
fwrite(artifact_manifest, file.path(project_dir, "metadata", "stage01_artifact_manifest_sha256.csv"))

final <- list(
  generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
  stage0_status = stage0$status,
  stage1_status = stage1$status,
  independent_validation = sprintf("%d/%d PASS", sum(validation$pass), nrow(validation)),
  full_mec_n = stage1$full_mec_n,
  adolescent_primary_n = stage1$adolescent_primary_n,
  survey_degrees_freedom = stage1$survey_degrees_freedom_adolescent_domain,
  dxa_unlocked = FALSE,
  pax_processing_started = FALSE,
  next_authorized_stage = "Stage 2 PAX minute preprocessing only after author review"
)
yaml::write_yaml(final, file.path(project_dir, "results/qc/stage01_final_status.yml"))
cat("Stage 0-1 finalization PASS.\n")

