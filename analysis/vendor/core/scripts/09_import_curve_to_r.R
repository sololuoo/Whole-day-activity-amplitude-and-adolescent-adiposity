#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table); library(yaml)})
args <- commandArgs(trailingOnly = TRUE)
project_dir <- normalizePath(args[[1]], mustWork = TRUE)
tag <- if (length(args) > 1L && args[[2]] == "dryrun") "curve_dryrun" else "curve_stage3"
path <- file.path(project_dir, "data_derived", tag, "pax_person_curve_288.csv.gz")
x <- fread(cmd = sprintf("gzip -dc %s", shQuote(path)))
key <- x[, .(cycle, SEQN)]
mat <- as.matrix(x[, setdiff(names(x), c("cycle", "SEQN")), with = FALSE])
storage.mode(mat) <- "double"
stopifnot(ncol(mat) == 288L, nrow(mat) == nrow(key), all(is.finite(mat)), !anyDuplicated(paste(key$cycle, key$SEQN)))
rownames(mat) <- paste(key$cycle, key$SEQN, sep = "_")
saveRDS(list(key = key, curve = mat), file.path(project_dir, "data_derived", tag, "pax_person_curve_matrix.rds"), compress = "xz")
cat(sprintf("R curve import PASS: %d x %d\n", nrow(mat), ncol(mat)))
