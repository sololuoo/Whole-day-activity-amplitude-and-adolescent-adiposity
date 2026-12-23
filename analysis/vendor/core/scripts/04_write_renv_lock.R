#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, warn = 1)
args <- commandArgs(trailingOnly = TRUE)
project_dir <- if (length(args)) normalizePath(args[[1]], mustWork = TRUE) else normalizePath(getwd(), mustWork = TRUE)

required <- c(
  "renv", "haven", "data.table", "yaml", "jsonlite", "digest", "survey",
  "targets", "testthat", "dplyr", "readr", "tidyr", "purrr", "tibble"
)
available <- vapply(required, requireNamespace, logical(1), quietly = TRUE)
if (!all(available)) stop("Cannot lock unavailable packages: ", paste(required[!available], collapse = ", "), call. = FALSE)

records <- vapply(required, function(pkg) {
  sprintf("%s@%s", pkg, as.character(utils::packageVersion(pkg)))
}, character(1))

# record() writes lockfile metadata without installing a duplicate project
# library. The exact tested binaries remain captured by conda --explicit.
renv::record(records, project = project_dir)
lock <- renv::lockfile_read(file.path(project_dir, "renv.lock"))
locked <- names(lock$Packages)
if (!all(required %in% locked)) stop("renv.lock is missing: ", paste(setdiff(required, locked), collapse = ", "), call. = FALSE)
cat(sprintf("renv.lock PASS: %d direct packages recorded.\n", length(required)))
