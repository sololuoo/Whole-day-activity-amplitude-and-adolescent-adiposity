#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
project_dir <- normalizePath(args[[1]], mustWork = TRUE)
x <- readRDS(file.path(project_dir, "data_derived", "mec_full_frame.rds"))
ids <- as.data.table(x)[eligible_age_primary == TRUE, .(cycle, SEQN)]
stopifnot(nrow(ids) == 2636L, !anyDuplicated(paste(ids$cycle, ids$SEQN)))
fwrite(ids, file.path(project_dir, "metadata", "adolescent_ids_stage1.csv"))
cat("Adolescent ID export PASS\n")

