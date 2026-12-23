#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, warn = 1, survey.lonely.psu = "adjust")
suppressPackageStartupMessages({
  library(data.table)
  library(haven)
  library(yaml)
  library(survey)
})

args <- commandArgs(trailingOnly = TRUE)
project_dir <- if (length(args) >= 1L) normalizePath(args[[1L]], mustWork = TRUE) else normalizePath(getwd(), mustWork = TRUE)
cfg <- yaml::read_yaml(file.path(project_dir, "config", "analysis.yml"))
raw_dir <- normalizePath(cfg$raw_dir, mustWork = TRUE)

stage0_gate <- file.path(project_dir, "results", "qc", "raw_data_audit_summary.yml")
if (!file.exists(stage0_gate)) stop("Stage 0 gate missing; run scripts 00 and 01 first", call. = FALSE)
gate <- yaml::read_yaml(stage0_gate)
if (!identical(gate$status, "PASS")) stop("Stage 0 gate is not PASS", call. = FALSE)

keep <- c(
  "SEQN", "RIDAGEYR", "RIDEXAGM", "RIAGENDR", "RIDRETH3", "INDFMPIR",
  "DMDHREDU", "DMDHSEDU", "RIDEXMON", "SDMVSTRA", "SDMVPSU", "WTMEC2YR"
)

read_cycle <- function(suffix, label) {
  path <- file.path(raw_dir, sprintf("DEMO_%s.XPT", suffix))
  x <- as.data.table(haven::read_xpt(path))
  missing_vars <- setdiff(keep, names(x))
  if (length(missing_vars)) stop("Missing variables in ", basename(path), ": ", paste(missing_vars, collapse = ", "), call. = FALSE)
  x <- x[, ..keep]
  x[, `:=`(cycle = suffix, cycle_label = label)]
  if (anyDuplicated(x$SEQN)) stop("Duplicate SEQN within cycle ", suffix, call. = FALSE)
  x[]
}

g_demo <- read_cycle("G", "2011-2012")
h_demo <- read_cycle("H", "2013-2014")
overlap <- intersect(g_demo$SEQN, h_demo$SEQN)
if (length(overlap)) stop("SEQN overlaps across cycles; composite key cannot rescue unexpected released-ID overlap", call. = FALSE)
demo_all <- rbindlist(list(g_demo, h_demo), use.names = TRUE)
demo_all[, mec_eligible_record := !is.na(WTMEC2YR) & WTMEC2YR > 0]
mec <- demo_all[mec_eligible_record == TRUE]
if (!nrow(mec)) stop("No positive-weight MEC records found", call. = FALSE)
setcolorder(mec, c("cycle", "cycle_label", "SEQN", setdiff(names(mec), c("cycle", "cycle_label", "SEQN"))))

valid_edu <- function(x) fifelse(!is.na(x) & x %between% c(1, 5), as.numeric(x), NA_real_)
mec[, edu_ref_valid := valid_edu(DMDHREDU)]
mec[, edu_spouse_valid := valid_edu(DMDHSEDU)]
mec[, household_education := {
  a <- edu_ref_valid
  b <- edu_spouse_valid
  fifelse(is.na(a) & is.na(b), NA_real_, pmax(a, b, na.rm = TRUE))
}]

mec[, eligible_age_primary := !is.na(RIDEXAGM) & RIDEXAGM >= cfg$age_definition$lower_months_inclusive & RIDEXAGM < cfg$age_definition$upper_months_exclusive]
mec[, eligible_age_screen := !is.na(RIDAGEYR) & RIDAGEYR >= cfg$age_definition$lower_years_inclusive & RIDAGEYR <= cfg$age_definition$upper_years_inclusive]
mec[, WTMEC4YR := WTMEC2YR / cfg$weights$pooling_divisor]
mec[, key_cycle_seqn := sprintf("%s_%05d", cycle, as.integer(SEQN))]

if (anyDuplicated(mec$key_cycle_seqn)) stop("Composite key is not unique", call. = FALSE)
if (any(is.na(mec$SDMVSTRA) | is.na(mec$SDMVPSU))) stop("Missing survey design variables in full MEC frame", call. = FALSE)
if (any(is.na(mec$WTMEC2YR) | mec$WTMEC2YR <= 0)) stop("Non-positive or missing MEC weights remained after MEC filtering", call. = FALSE)
age_discordance <- mec[eligible_age_primary != eligible_age_screen]
age_consistency <- mec[!is.na(RIDEXAGM) & !is.na(RIDAGEYR), .(
  age_month_minus_interview_year_month = RIDEXAGM - 12 * RIDAGEYR
)]
# RIDAGEYR is age at screening/interview, whereas RIDEXAGM is age in months at
# the MEC exam. A birthday between interview and exam can therefore produce a
# non-zero, and occasionally >=12-month, difference. Flag only implausible
# ordering/ranges here; preserve boundary discordance as a reported QC result.
if (any(age_consistency$age_month_minus_interview_year_month < 0 |
        age_consistency$age_month_minus_interview_year_month > 23)) {
  stop("Implausible discordance between RIDAGEYR and RIDEXAGM (>23 or <0 months)", call. = FALSE)
}

design <- survey::svydesign(
  ids = ~SDMVPSU,
  strata = ~SDMVSTRA,
  weights = ~WTMEC4YR,
  nest = TRUE,
  data = as.data.frame(mec)
)
adolescent_design <- subset(design, eligible_age_primary)

count_row <- function(dt, label) data.table(metric = label, value = nrow(dt))
counts <- rbindlist(list(
  count_row(demo_all, "full_demo_n"),
  count_row(demo_all[mec_eligible_record == FALSE], "excluded_non_mec_or_zero_weight_n"),
  count_row(mec, "full_mec_n"),
  count_row(mec[cycle == "G"], "cycle_G_n"),
  count_row(mec[cycle == "H"], "cycle_H_n"),
  count_row(mec[eligible_age_primary == TRUE], "adolescent_primary_n"),
  count_row(mec[eligible_age_screen == TRUE], "adolescent_screen_n"),
  count_row(age_discordance, "age_definition_discordant_n"),
  count_row(mec[eligible_age_primary & !eligible_age_screen], "primary_only_boundary_n"),
  count_row(mec[!eligible_age_primary & eligible_age_screen], "screen_only_boundary_n"),
  count_row(mec[eligible_age_primary & is.na(INDFMPIR)], "adolescent_missing_PIR_n"),
  count_row(mec[eligible_age_primary & is.na(household_education)], "adolescent_missing_household_education_n")
))

cycle_qc <- mec[, .(
  n = .N,
  adolescent_primary_n = sum(eligible_age_primary),
  adolescent_screen_n = sum(eligible_age_screen),
  missing_RIDEXAGM_n = sum(is.na(RIDEXAGM)),
  missing_PIR_n = sum(is.na(INDFMPIR)),
  missing_household_education_n = sum(is.na(household_education)),
  min_WTMEC2YR = min(WTMEC2YR),
  max_WTMEC2YR = max(WTMEC2YR),
  strata_n = uniqueN(SDMVSTRA),
  psu_within_strata_n = uniqueN(paste(SDMVSTRA, SDMVPSU, sep = ":"))
), by = .(cycle, cycle_label)]

age_qc <- mec[eligible_age_screen == TRUE, .(
  n = .N,
  exact_months_available_n = sum(!is.na(RIDEXAGM)),
  min_exam_months = suppressWarnings(min(RIDEXAGM, na.rm = TRUE)),
  max_exam_months = suppressWarnings(max(RIDEXAGM, na.rm = TRUE))
), by = .(cycle, RIDAGEYR)]

weighted_age_sex <- as.data.table(survey::svyby(
  ~eligible_age_primary,
  ~cycle + RIAGENDR,
  design,
  survey::svymean,
  na.rm = TRUE,
  vartype = c("se", "ci")
))

saveRDS(mec, file.path(project_dir, "data_derived", "mec_full_frame.rds"), compress = "xz")
saveRDS(design, file.path(project_dir, "data_derived", "mec_full_survey_design.rds"), compress = "xz")
saveRDS(adolescent_design, file.path(project_dir, "data_derived", "mec_adolescent_domain_design.rds"), compress = "xz")
fwrite(counts, file.path(project_dir, "results", "qc", "mec_frame_counts.csv"))
fwrite(cycle_qc, file.path(project_dir, "results", "qc", "mec_cycle_qc.csv"))
fwrite(age_qc, file.path(project_dir, "results", "qc", "mec_age_qc.csv"))
fwrite(age_discordance, file.path(project_dir, "results", "qc", "mec_age_definition_discordance.csv"))
fwrite(weighted_age_sex, file.path(project_dir, "results", "qc", "mec_weighted_age_eligibility_by_cycle_sex.csv"))

manifest <- list(
  generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
  status = "PASS",
  full_mec_n = nrow(mec),
  adolescent_primary_n = mec[eligible_age_primary == TRUE, .N],
  primary_age_rule = "144 <= RIDEXAGM < 240",
  sensitivity_age_rule = "12 <= RIDAGEYR <= 19",
  pooled_weight_rule = "WTMEC4YR = WTMEC2YR / 2",
  survey_design = "ids=SDMVPSU; strata=SDMVSTRA; weights=WTMEC4YR; nest=TRUE",
  survey_degrees_freedom_full = survey::degf(design),
  survey_degrees_freedom_adolescent_domain = survey::degf(adolescent_design),
  outcome_data_read = FALSE,
  pax_minute_data_read = FALSE
)
yaml::write_yaml(manifest, file.path(project_dir, "results", "qc", "mec_frame_summary.yml"))
cat(sprintf("MEC frame PASS: full n=%d; adolescent n=%d; survey df=%d\n",
            nrow(mec), mec[eligible_age_primary == TRUE, .N], survey::degf(adolescent_design)))
