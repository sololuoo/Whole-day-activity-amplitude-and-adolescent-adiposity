#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, warn = 1)
suppressPackageStartupMessages({
  library(data.table)
  library(haven)
  library(yaml)
})

args <- commandArgs(trailingOnly = TRUE)
project_dir <- if (length(args)) normalizePath(args[[1]], mustWork = TRUE) else normalizePath(getwd(), mustWork = TRUE)
cfg <- yaml::read_yaml(file.path(project_dir, "config", "analysis.yml"))
raw_dir <- normalizePath(cfg$raw_dir, mustWork = TRUE)

files <- c("PAXHD_G.XPT", "PAXHD_H.XPT", "PAXMIN_G.XPT", "PAXMIN_H.XPT")
out <- vector("list", length(files))
samples <- vector("list", length(files))
for (i in seq_along(files)) {
  path <- file.path(raw_dir, files[[i]])
  t0 <- proc.time()[["elapsed"]]
  x <- haven::read_xpt(path, n_max = 20L)
  elapsed <- proc.time()[["elapsed"]] - t0
  out[[i]] <- data.table(
    file = files[[i]],
    variable = names(x),
    class = vapply(x, function(z) paste(class(z), collapse = ";"), character(1)),
    label = vapply(x, function(z) {
      lab <- attr(z, "label")
      if (is.null(lab)) NA_character_ else as.character(lab)
    }, character(1)),
    n_sample_rows = nrow(x),
    read_seconds = elapsed
  )
  samples[[i]] <- as.data.table(x)
  samples[[i]][, source_file := files[[i]]]
}
fwrite(rbindlist(out), file.path(project_dir, "results", "qc", "pax_structure_audit.csv"))
saveRDS(samples, file.path(project_dir, "results", "qc", "pax_structure_samples.rds"), compress = "xz")
cat("PAX structure inspection PASS.\n")

