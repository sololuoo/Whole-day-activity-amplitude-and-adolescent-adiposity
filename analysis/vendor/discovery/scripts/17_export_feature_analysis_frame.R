#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
})

default_root <- "@HISTORY_STAGE@"
root <- Sys.getenv("NHANES_PROJECT_ROOT", unset = default_root)
root <- normalizePath(root, mustWork = TRUE)

stage7<-file.path(root,"results","stage7")
f1<-fromJSON(file.path(root,"results","stage6","F1_decision.json"))
candidate_csv<-Sys.getenv("NHANES_CANDIDATE_INPUT")
stopifnot(file.exists(candidate_csv))
registry <- fromJSON(
  file.path(root, "config", "feature_candidate_registry.json"),
  simplifyVector = FALSE
)
eligible_ids <- unlist(f1$eligible_candidate_ids, use.names = FALSE)
eligible <- Filter(
  function(candidate) candidate$candidate_id %in% eligible_ids,
  registry$candidates
)
if (length(eligible) != length(eligible_ids)) stop("eligible registry mapping failed")
eligible <- eligible[match(eligible_ids, vapply(eligible, `[[`, character(1), "candidate_id"))]
components <- unlist(lapply(eligible, `[[`, "components"), use.names = FALSE)
if (anyDuplicated(components)) stop("eligible registry component mapping is not unique")
if (!identical(
  as.integer(vapply(eligible, `[[`, numeric(1), "df")),
  as.integer(vapply(eligible, function(candidate) length(candidate$components), numeric(1)))
)) stop("registered df/component mapping failed")

paths <- fromJSON(file.path(root, "config", "paths.json"))
frame <- as.data.table(readRDS(paths$mec_stage5_analysis_frame))
if (nrow(frame) != 19151L) stop("full MEC frame does not contain 19,151 rows")
if (anyDuplicated(frame, by = c("cycle", "SEQN"))) stop("duplicate full MEC key")

required_mec <- c(
  "cycle", "SEQN", "SDMVSTRA", "SDMVPSU", "WTMEC2YR", "WTMEC4YR",
  "age_years_exam", "RIAGENDR", "RIDRETH3", "INDFMPIR", "RIDEXMON",
  "DXDTOPF", "DXDTRPF", "domain_total_fat_complete_case",
  "domain_trunk_fat_complete_case"
)
if (!all(required_mec %in% names(frame))) {
  stop("required MEC association field is missing: ", paste(setdiff(required_mec, names(frame)), collapse = ","))
}
frame <- frame[, ..required_mec]

candidate <- as.data.table(read.csv(gzfile(candidate_csv), check.names = FALSE))
expected_candidate <- c(
  "cycle", "SEQN", "quantity_z", "intensity_gradient_z", "M60_z",
  paste0(components, "_z")
)
if (!identical(names(candidate), expected_candidate)) stop("candidate conversion column contract failed")
if (nrow(candidate) != 1830L) stop("candidate conversion row count failed")
if (anyDuplicated(candidate, by = c("cycle", "SEQN"))) stop("duplicate frozen candidate key")

analysis <- merge(frame, candidate, by = c("cycle", "SEQN"), all.x = TRUE, sort = FALSE)
if (nrow(analysis) != 19151L) stop("analysis merge did not retain the full MEC frame")
if (anyDuplicated(analysis, by = c("cycle", "SEQN"))) stop("analysis merge created duplicate key")

destination <- file.path(stage7, "candidate_analysis_frame.csv.gz")
connection <- gzfile(destination, open = "wt", compression = 9)
tryCatch(
  write.csv(analysis, connection, row.names = FALSE, na = ""),
  finally = close(connection)
)

check <- as.data.table(read.csv(gzfile(destination), check.names = FALSE))
if (nrow(check) != nrow(analysis) || !identical(names(check), names(analysis))) {
  stop("candidate analysis frame round-trip verification failed")
}
cat(sprintf(
  "STAGE7_ANALYSIS_FRAME_PASS full_mec_n=%d candidate_n=%d eligible_candidates=%d eligible_components=%d\n",
  nrow(analysis), nrow(candidate), length(eligible_ids), length(components)
))
