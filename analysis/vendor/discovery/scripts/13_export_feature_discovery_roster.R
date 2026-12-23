#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
})

root <- Sys.getenv("NHANES_PROJECT_ROOT", "@HISTORY_STAGE@")
python <- "@PYTHON_EXECUTABLE@"
paths <- fromJSON(file.path(root, "config", "paths.json"))
full_frame <- as.data.table(readRDS(paths$mec_stage5_analysis_frame))

allowed <- c("cycle", "SEQN", "SDMVSTRA", "SDMVPSU", "WTMEC2YR", "WTMEC4YR",
             "age_years_exam", "RIAGENDR", "RIDRETH3", "INDFMPIR", "RIDEXMON")
stopifnot(!any(c("DXDTOPF", "DXDTRPF") %in% allowed), all(allowed %in% names(full_frame)))

parquet <- file.path(root, "results", "stage2", "frozen_activity_architecture.parquet")
code <- paste(
  "import pandas as pd, sys;",
  "pd.read_parquet(sys.argv[1])[[\"cycle\",\"SEQN\",\"quantity_z\",\"intensity_gradient_z\",\"M60_z\"]].to_csv(sys.stdout,index=False)"
)
exposure_keys <- fread(cmd = paste(shQuote(python), "-c", shQuote(code), shQuote(parquet)))
stopifnot(nrow(exposure_keys) == 1830L, !anyDuplicated(exposure_keys, by = c("cycle", "SEQN")))

roster <- merge(full_frame[, ..allowed], exposure_keys, by = c("cycle", "SEQN"), all.y = TRUE, sort = TRUE)
stopifnot(nrow(roster) == 1830L, !anyDuplicated(roster, by = c("cycle", "SEQN")))
stopifnot(!any(c("DXDTOPF", "DXDTRPF") %in% names(roster)))
out <- file.path(root, "results", "stage6", "feature_discovery_roster.csv")
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
fwrite(roster, out)
cat("FEATURE_DISCOVERY_OPAQUE_ROSTER_PASS\n")
