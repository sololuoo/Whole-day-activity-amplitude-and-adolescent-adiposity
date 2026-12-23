#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))
root <- "@HISTORY_STAGE@"
source_root <- "@CORE_STAGE@"
frame <- as.data.table(readRDS(file.path(source_root, "data_derived/stage6_covariates_mi/mec_stage6_encoded_frame.rds")))
needed <- c("cycle", "SEQN", "SDMVSTRA", "SDMVPSU", "WTMEC4YR", "eligible_age_primary")
stopifnot(all(needed %in% names(frame)), nrow(frame) == 19151L)
roster <- frame[eligible_age_primary %in% TRUE, ..needed]
stopifnot(nrow(roster) == 2636L, !anyDuplicated(roster, by = c("cycle", "SEQN")))
setorder(roster, cycle, SEQN)
fwrite(roster, file.path(root, "metadata/stage5_opaque_age_roster.csv"))
cat("STAGE5_OPAQUE_ROSTER_PASS\n")
