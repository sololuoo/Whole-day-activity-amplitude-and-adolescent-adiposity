#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[[1L]] else ".", mustWork = TRUE)
suppressPackageStartupMessages({
  library(haven)
  library(yaml)
})

cfg <- yaml::read_yaml(file.path(root, "config", "analysis.yml"))
stopifnot(identical(cfg$stage5_domains$race_ethnicity_variable, "RIDRETH3"))

allowed <- c(1, 2, 3, 4, 6, 7)
for (cycle in c("G", "H")) {
  path <- file.path(cfg$raw_dir, sprintf("DEMO_%s.XPT", cycle))
  demo <- haven::read_xpt(path, col_select = c("SEQN", "RIDRETH3"))
  stopifnot("RIDRETH3" %in% names(demo))
  observed <- sort(unique(as.numeric(demo$RIDRETH3[!is.na(demo$RIDRETH3)])))
  if (!all(observed %in% allowed)) {
    stop("Unexpected RIDRETH3 codes in cycle ", cycle, ": ",
         paste(setdiff(observed, allowed), collapse = ", "), call. = FALSE)
  }
  if (!all(allowed %in% observed)) {
    stop("Not all six RIDRETH3 categories are represented in cycle ", cycle,
         call. = FALSE)
  }
}

cat("RIDRETH3_RAW_AND_CONFIG_CONTRACT_PASS\n")
