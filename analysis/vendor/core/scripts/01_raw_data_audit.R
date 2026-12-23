#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, warn = 1)
suppressPackageStartupMessages({
  library(data.table)
  library(haven)
  library(yaml)
  library(digest)
})

args <- commandArgs(trailingOnly = TRUE)
project_dir <- if (length(args) >= 1L) normalizePath(args[[1L]], mustWork = TRUE) else normalizePath(getwd(), mustWork = TRUE)
cfg <- yaml::read_yaml(file.path(project_dir, "config", "analysis.yml"))
raw_dir <- normalizePath(cfg$raw_dir, mustWork = TRUE)
required_file <- file.path(project_dir, "config", "required_files.csv")
stopifnot(file.exists(required_file))
req <- fread(required_file, colClasses = list(character = c("file", "module", "cycle")))

paths <- file.path(raw_dir, req$file)
info <- file.info(paths)
audit <- copy(req)
audit[, path := paths]
audit[, exists := !is.na(info$size)]
audit[, size_bytes := as.numeric(info$size)]
audit[, modified_at := format(info$mtime, "%Y-%m-%dT%H:%M:%S%z")]
audit[, readable := exists & file.access(path, 4L) == 0L]

if (any(req$required & !audit$readable)) {
  missing <- audit[required == TRUE & readable == FALSE, file]
  fwrite(audit, file.path(project_dir, "results", "qc", "raw_file_audit_pre_hash.csv"))
  stop("Required raw files missing/unreadable: ", paste(missing, collapse = ", "), call. = FALSE)
}

sha256_file <- function(path) digest::digest(file = path, algo = "sha256", serialize = FALSE)
audit[, sha256 := vapply(path, sha256_file, character(1))]
fwrite(audit, file.path(project_dir, "metadata", "raw_file_manifest_sha256.csv"))

demo_required <- c(
  "SEQN", "RIDAGEYR", "RIDEXAGM", "RIAGENDR", "RIDRETH3", "INDFMPIR",
  "DMDHREDU", "DMDHSEDU", "RIDEXMON", "SDMVSTRA", "SDMVPSU", "WTMEC2YR"
)

read_demo_metadata <- function(file, cycle) {
  x <- haven::read_xpt(file, n_max = 5L)
  vars <- names(x)
  data.table(
    cycle = cycle,
    file = basename(file),
    variable = demo_required,
    present = demo_required %in% vars,
    type = vapply(demo_required, function(v) {
      if (!v %in% vars) return(NA_character_)
      paste(class(x[[v]]), collapse = ";")
    }, character(1))
  )
}

demo_vars <- rbindlist(list(
  read_demo_metadata(file.path(raw_dir, "DEMO_G.XPT"), "G"),
  read_demo_metadata(file.path(raw_dir, "DEMO_H.XPT"), "H")
))
fwrite(demo_vars, file.path(project_dir, "results", "qc", "demo_variable_audit.csv"))

manifest_original <- file.path(raw_dir, "nhanes_download_manifest.csv")
download_manifest_present <- file.exists(manifest_original) && file.access(manifest_original, 4L) == 0L

summary <- list(
  generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
  required_files = nrow(audit[required == TRUE]),
  required_files_readable = nrow(audit[required == TRUE & readable == TRUE]),
  optional_files_missing = audit[required == FALSE & readable == FALSE, file],
  demo_required_variables = length(demo_required),
  demo_required_variables_present_both_cycles = all(demo_vars$present),
  source_download_manifest_present = download_manifest_present,
  raw_dir_policy = "read-only by workflow contract",
  status = if (all(audit[required == TRUE, readable]) && all(demo_vars$present)) "PASS" else "FAIL"
)
yaml::write_yaml(summary, file.path(project_dir, "results", "qc", "raw_data_audit_summary.yml"))

if (!all(demo_vars$present)) {
  bad <- demo_vars[present == FALSE, paste(cycle, variable, sep = ":")]
  stop("DEMO variable gate FAILED: ", paste(bad, collapse = ", "), call. = FALSE)
}
cat(sprintf("Raw-data gate PASS: %d required files readable; all DEMO variables present.\n", summary$required_files))
