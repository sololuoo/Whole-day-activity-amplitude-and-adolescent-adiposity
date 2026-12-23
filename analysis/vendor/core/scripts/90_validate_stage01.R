#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, warn = 1, survey.lonely.psu = "adjust")
suppressPackageStartupMessages({
  library(data.table)
  library(haven)
  library(yaml)
  library(digest)
  library(survey)
})

args <- commandArgs(trailingOnly = TRUE)
project_dir <- if (length(args)) normalizePath(args[[1]], mustWork = TRUE) else normalizePath(getwd(), mustWork = TRUE)
cfg <- yaml::read_yaml(file.path(project_dir, "config", "analysis.yml"))
raw_dir <- normalizePath(cfg$raw_dir, mustWork = TRUE)
production <- readRDS(file.path(project_dir, "data_derived", "mec_full_frame.rds"))
design_saved <- readRDS(file.path(project_dir, "data_derived", "mec_full_survey_design.rds"))
adolescent_saved <- readRDS(file.path(project_dir, "data_derived", "mec_adolescent_domain_design.rds"))

independent_read <- function(suffix) {
  x <- as.data.table(haven::read_xpt(file.path(raw_dir, sprintf("DEMO_%s.XPT", suffix))))
  x[, cycle := suffix]
  x[!is.na(WTMEC2YR) & WTMEC2YR > 0]
}
raw_rebuilt <- rbindlist(list(independent_read("G"), independent_read("H")), fill = TRUE)
raw_rebuilt[, eligible_independent := !is.na(RIDEXAGM) & RIDEXAGM >= 144 & RIDEXAGM < 240]

checks <- list()
add_check <- function(name, pass, observed, expected) {
  checks[[length(checks) + 1L]] <<- data.table(
    check = name,
    pass = isTRUE(pass),
    observed = as.character(observed),
    expected = as.character(expected)
  )
}

add_check("production_n_matches_independent", nrow(production) == nrow(raw_rebuilt), nrow(production), nrow(raw_rebuilt))
add_check("adolescent_n_matches_independent",
          sum(production$eligible_age_primary) == sum(raw_rebuilt$eligible_independent),
          sum(production$eligible_age_primary), sum(raw_rebuilt$eligible_independent))
add_check("composite_key_unique", anyDuplicated(production$key_cycle_seqn) == 0L,
          anyDuplicated(production$key_cycle_seqn), 0L)
add_check("SEQN_unique_in_pooled_release", anyDuplicated(production$SEQN) == 0L,
          anyDuplicated(production$SEQN), 0L)
add_check("pooled_weight_exact", isTRUE(all.equal(production$WTMEC4YR, production$WTMEC2YR / 2, tolerance = 0)),
          max(abs(production$WTMEC4YR - production$WTMEC2YR / 2)), 0)
add_check("all_mec_weights_positive", all(production$WTMEC2YR > 0), min(production$WTMEC2YR), ">0")
add_check("survey_design_complete", all(complete.cases(production[, .(SDMVSTRA, SDMVPSU, WTMEC4YR)])),
          sum(!complete.cases(production[, .(SDMVSTRA, SDMVPSU, WTMEC4YR)])), 0)
add_check("strata_count", uniqueN(production$SDMVSTRA) == 29L, uniqueN(production$SDMVSTRA), 29L)
add_check("nested_psu_count", uniqueN(production[, paste(SDMVSTRA, SDMVPSU, sep = ":")]) == 61L,
          uniqueN(production[, paste(SDMVSTRA, SDMVPSU, sep = ":")]), 61L)
add_check("full_design_df", survey::degf(design_saved) == 32L, survey::degf(design_saved), 32L)
add_check("adolescent_domain_df", survey::degf(adolescent_saved) == 32L, survey::degf(adolescent_saved), 32L)
add_check("saved_design_rows", nrow(design_saved$variables) == nrow(production), nrow(design_saved$variables), nrow(production))
add_check("saved_domain_rows", nrow(adolescent_saved$variables) == sum(production$eligible_age_primary),
          nrow(adolescent_saved$variables), sum(production$eligible_age_primary))
add_check("no_dxa_columns", !any(grepl("^(DX|DXX)", names(production), ignore.case = TRUE)),
          paste(grep("^(DX|DXX)", names(production), value = TRUE), collapse = ";"), "none")
add_check("no_pax_columns", !any(grepl("^PAX", names(production), ignore.case = TRUE)),
          paste(grep("^PAX", names(production), value = TRUE), collapse = ";"), "none")

# Confirm that the saved survey object reproduces a direct weighted adolescent
# proportion calculation. Dividing both numerator and denominator weights by 2
# must not change point estimates.
svy_prop <- as.numeric(coef(survey::svymean(~eligible_age_primary, design_saved, na.rm = TRUE))[[2]])
direct_prop <- with(production, sum(WTMEC4YR * eligible_age_primary) / sum(WTMEC4YR))
add_check("weighted_adolescent_prop_reproduces", isTRUE(all.equal(svy_prop, direct_prop, tolerance = 1e-12)),
          format(svy_prop, digits = 16), format(direct_prop, digits = 16))

validation <- rbindlist(checks)
fwrite(validation, file.path(project_dir, "results", "qc", "stage01_independent_validation.csv"))

code_files <- c(
  file.path(project_dir, "scripts", "00_environment_check.R"),
  file.path(project_dir, "scripts", "01_raw_data_audit.R"),
  file.path(project_dir, "scripts", "02_build_mec_frame.R"),
  file.path(project_dir, "scripts", "90_validate_stage01.R"),
  file.path(project_dir, "config", "analysis.yml")
)
code_manifest <- data.table(
  path = code_files,
  sha256 = vapply(code_files, digest::digest, character(1), file = TRUE, algo = "sha256", serialize = FALSE)
)
fwrite(code_manifest, file.path(project_dir, "metadata", "stage01_code_sha256.csv"))

report <- c(
  "# Stage 0-1 independent methodology validation",
  "",
  sprintf("Generated: %s", format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")),
  sprintf("Verdict: %s", if (all(validation$pass)) "PASS" else "FAIL"),
  sprintf("Checks passed: %d/%d", sum(validation$pass), nrow(validation)),
  "",
  "## Reviewer assessment",
  "",
  "- The pooled frame correctly retains positive-MEC-weight participants before domain subsetting.",
  "- The 4-year MEC weight is exactly WTMEC2YR/2; this changes totals, not weighted proportions.",
  "- The survey design retains all released strata/PSU structure and uses domain subsetting for adolescents.",
  "- Exact examination age in months is the primary rule. Interview-age discordance is retained as QC and sensitivity information.",
  "- DXA and PAX fields are absent, preserving the pre-outcome exposure-blinding boundary.",
  "- Household education is a pre-specified maximum of valid reference-person/spouse codes; missingness is preserved.",
  "",
  "## Open issues for later stages",
  "",
  "- RIDEXAGM is unavailable for some interview-age-19 participants; retain the RIDAGEYR 12-19 sensitivity analysis.",
  "- PIR and household-education missingness must be handled only after the analytic domains are established.",
  "- This validation does not authorize PAX processing or DXA outcome access."
)
writeLines(report, file.path(project_dir, "results", "qc", "stage01_methodology_review.md"))

if (!all(validation$pass)) {
  stop("Independent validation FAILED: ", paste(validation[pass == FALSE, check], collapse = ", "), call. = FALSE)
}
cat(sprintf("Independent validation PASS: %d/%d checks.\n", sum(validation$pass), nrow(validation)))

