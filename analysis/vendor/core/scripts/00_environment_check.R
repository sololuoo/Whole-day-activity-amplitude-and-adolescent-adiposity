#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, warn = 1)

args <- commandArgs(trailingOnly = TRUE)
project_dir <- if (length(args) >= 1L) normalizePath(args[[1L]], mustWork = TRUE) else normalizePath(getwd(), mustWork = TRUE)
config_file <- file.path(project_dir, "config", "analysis.yml")

required_pkgs <- c(
  "haven", "data.table", "yaml", "jsonlite", "digest", "survey",
  "targets", "renv", "testthat", "dplyr", "readr", "tidyr", "purrr", "tibble"
)

stop_with <- function(...) stop(sprintf(...), call. = FALSE)
if (!file.exists(config_file)) stop_with("Missing configuration: %s", config_file)
if (!requireNamespace("yaml", quietly = TRUE)) stop_with("Package 'yaml' is required before configuration can be read")

cfg <- yaml::read_yaml(config_file)
raw_dir <- normalizePath(cfg$raw_dir, mustWork = TRUE)
if (!identical(normalizePath(cfg$project_dir, mustWork = TRUE), project_dir)) {
  stop_with("Configured project_dir does not match execution directory")
}

dirs <- c(
  "config", "metadata", "R", "scripts", "data_derived", "results/qc",
  "results/tables", "results/models", "results/figures", "results/source_data", "logs"
)
for (d in dirs) dir.create(file.path(project_dir, d), recursive = TRUE, showWarnings = FALSE)

write_probe <- file.path(project_dir, "logs", sprintf(".write_probe_%s", Sys.getpid()))
writeLines("project write test", write_probe)
unlink(write_probe)

pkg_available <- vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)
pkg_versions <- vapply(required_pkgs, function(x) {
  if (requireNamespace(x, quietly = TRUE)) as.character(utils::packageVersion(x)) else NA_character_
}, character(1))

disk_kb <- function(path) {
  out <- system2("df", c("-Pk", shQuote(path)), stdout = TRUE, stderr = TRUE)
  if (length(out) < 2L) return(NA_real_)
  fields <- strsplit(trimws(tail(out, 1L)), "[[:space:]]+")[[1L]]
  suppressWarnings(as.numeric(fields[[4L]]))
}

env_check <- data.frame(
  check = c(
    "R_version_at_least_4_3", "project_writable", "raw_dir_readable",
    "raw_dir_read_only_workflow_contract", "project_free_space_at_least_10GiB",
    paste0("package_", required_pkgs)
  ),
  pass = c(
    getRversion() >= "4.3.0", file.access(project_dir, 2L) == 0L,
    file.access(raw_dir, 4L) == 0L, TRUE,
    disk_kb(project_dir) >= 10 * 1024^2, pkg_available
  ),
  detail = c(
    as.character(getRversion()), project_dir, raw_dir,
    "No mutation probe performed; all scripts read raw files only",
    sprintf("available_kib=%.0f", disk_kb(project_dir)),
    ifelse(pkg_available, pkg_versions, "NOT_INSTALLED")
  ),
  stringsAsFactors = FALSE
)

data.table::fwrite(env_check, file.path(project_dir, "results", "qc", "environment_check.csv"))

system_info <- list(
  generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
  host = unname(Sys.info()[["nodename"]]),
  user = unname(Sys.info()[["user"]]),
  os = paste(Sys.info()[c("sysname", "release", "machine")], collapse = " "),
  R = R.version.string,
  project_dir = project_dir,
  raw_dir = raw_dir,
  raw_dir_policy = "read-only workflow contract; no write probe performed",
  packages = stats::setNames(as.list(pkg_versions), required_pkgs)
)
yaml::write_yaml(system_info, file.path(project_dir, "metadata", "environment.yml"))
writeLines(capture.output(sessionInfo()), file.path(project_dir, "metadata", "sessionInfo_stage0.txt"))

critical <- rep(TRUE, nrow(env_check))
if (any(!env_check$pass[critical])) {
  failed <- paste(env_check$check[critical & !env_check$pass], collapse = ", ")
  stop_with("Environment gate FAILED: %s", failed)
}

cat(sprintf("Environment gate PASS: %d checks; raw directory remained untouched.\n", nrow(env_check)))
