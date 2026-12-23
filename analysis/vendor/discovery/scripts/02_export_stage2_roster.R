#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
})

root <- "@HISTORY_STAGE@"
paths <- fromJSON(file.path(root, "config", "paths.json"))
frame <- as.data.table(readRDS(paths$mec_stage5_analysis_frame))

required <- c(
  "cycle", "SEQN", "SDMVSTRA", "SDMVPSU", "WTMEC4YR",
  "exposure_eligible", "domain_total_fat_complete_case",
  "domain_trunk_fat_complete_case"
)
stopifnot(all(required %in% names(frame)))

roster <- frame[
  exposure_eligible %in% TRUE,
  .(
    cycle,
    SEQN = as.integer(SEQN),
    SDMVSTRA = as.integer(SDMVSTRA),
    SDMVPSU = as.integer(SDMVPSU),
    WTMEC4YR = as.numeric(WTMEC4YR),
    domain_a = domain_total_fat_complete_case %in% TRUE,
    domain_b = domain_trunk_fat_complete_case %in% TRUE
  )
]
setorder(roster, cycle, SEQN)
stopifnot(nrow(roster) == 1830L)
stopifnot(!anyDuplicated(roster, by = c("cycle", "SEQN")))
stopifnot(all(is.finite(roster$WTMEC4YR) & roster$WTMEC4YR > 0))

dir.create(file.path(root, "metadata"), recursive = TRUE, showWarnings = FALSE)
fwrite(roster, file.path(root, "metadata", "stage2_opaque_roster.csv"))

summary <- list(
  n = nrow(roster),
  domain_a_n = roster[, sum(domain_a)],
  domain_b_n = roster[, sum(domain_b)],
  duplicate_keys = 0L,
  outcome_values_included = FALSE,
  all_checks_passed = TRUE
)
write_json(
  summary,
  file.path(root, "metadata", "stage2_opaque_roster_qc.json"),
  auto_unbox = TRUE,
  pretty = TRUE
)
