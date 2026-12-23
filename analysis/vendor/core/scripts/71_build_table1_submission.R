#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[[1]] else ".", mustWork = TRUE)
source(file.path(root, "scripts", "stage4_utils.R"))
options(stringsAsFactors = FALSE, warn = 1, survey.lonely.psu = "adjust")
suppressPackageStartupMessages({
  library(data.table)
  library(survey)
  library(yaml)
  library(jsonlite)
})

fail <- function(...) stop(paste0(...), call. = FALSE)
assert_true <- function(ok, message) if (!isTRUE(ok)) fail(message)

ct <- read_yaml(file.path(root, "config", "submission_integration_contract_v1.yml"))
for (g in list(c("19_verify_exposure_freeze.R", "EXPOSURE_FREEZE_GATE_PASS"),
               c("25_verify_stage6_covariate_mi_freeze.R", "STAGE6_COVARIATE_MI_FREEZE_GATE_PASS"))) {
  z <- system2("Rscript", c(file.path(root, "scripts", g[[1]]), root), stdout = TRUE, stderr = TRUE)
  assert_true(any(grepl(g[[2]], z, fixed = TRUE)), paste0("Required freeze gate failed: ", g[[1]]))
}
for (rel in names(ct$input_sha256)[names(ct$input_sha256) %chin%
                                    c("data_derived/stage6_covariates_mi/mec_stage6_encoded_frame.rds",
                                      "data_derived/curve_stage3/pax_person_curve_qc.csv")]) {
  assert_true(identical(sha256_file(file.path(root, rel)), as.character(ct$input_sha256[[rel]])),
              paste0("Frozen input hash mismatch: ", rel))
}

frame <- as.data.table(readRDS(file.path(root, "data_derived", "stage6_covariates_mi",
                                         "mec_stage6_encoded_frame.rds")))
qc <- fread(file.path(root, "data_derived", "curve_stage3", "pax_person_curve_qc.csv"))
assert_true(!anyDuplicated(qc, by = c("cycle", "SEQN")), "Duplicate participant keys in curve QC")
frame[qc, on = .(cycle, SEQN),
      `:=`(valid_days = i.valid_days,
           valid_weekdays = i.valid_weekdays,
           valid_weekend_days = i.valid_weekend_days,
           observed_bins = i.observed_bins,
           missing_bins = i.missing_bins)]
assert_true(nrow(frame) == as.integer(ct$expected$full_mec_n), "Full MEC frame row count changed")
assert_true(sum(frame$exposure_eligible %in% TRUE) == as.integer(ct$expected$exposure_n),
            "Frozen exposure-domain count changed")
assert_true(sum(!is.na(frame[exposure_eligible %in% TRUE]$valid_days)) == as.integer(ct$expected$exposure_n),
            "Curve QC did not join one-to-one to all exposure participants")

full_design <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTMEC4YR,
                         nest = TRUE, data = as.data.frame(frame))
assert_true(nrow(full_design$variables) == as.integer(ct$expected$full_mec_n), "Survey design frame changed")
assert_true(degf(full_design) == as.integer(ct$expected$design_df), "Survey design df changed")

profile_order <- c("high_amplitude_later_timed",
                   "intermediate_amplitude_earlier_timed",
                   "low_amplitude_late_timed")
profile_display <- c(
  high_amplitude_later_timed = "High-amplitude, later-timed",
  intermediate_amplitude_earlier_timed = "Intermediate-amplitude, earlier-timed",
  low_amplitude_late_timed = "Low-amplitude, late-timed"
)
groups <- c("overall", profile_order)
group_n <- c(overall = as.integer(ct$expected$exposure_n),
             vapply(ct$expected$profile_counts[profile_order], as.integer, integer(1)))
group_labels <- c(overall = sprintf("Overall (n = %s)", format(group_n[["overall"]], big.mark = ",")),
                  setNames(sprintf("%s (n = %s)", profile_display,
                                   format(group_n[profile_order], big.mark = ",", trim = TRUE)), profile_order))

group_design <- function(group) {
  keep <- full_design$variables$exposure_eligible %in% TRUE
  if (group != "overall") keep <- keep & full_design$variables$profile_label == group
  full_design[keep %in% TRUE, ]
}

base_row <- function(panel, row_order, characteristic, level, statistic, group, design,
                     n_nonmissing, n_numerator, estimate, se, formatted, denominator) {
  data.table(panel = panel, row_order = as.integer(row_order), characteristic = characteristic,
             level = level, statistic = statistic, group = group,
             group_label = unname(group_labels[[group]]), n_group = nrow(design$variables),
             n_nonmissing = as.integer(n_nonmissing), n_numerator = as.integer(n_numerator),
             estimate = as.numeric(estimate), se = as.numeric(se), formatted = formatted,
             denominator_definition = denominator)
}

continuous_rows <- function(panel, row_order, characteristic, variable, digits = 1,
                            domain_variable = NULL, denominator) {
  rbindlist(lapply(groups, function(group) {
    des <- group_design(group)
    keep <- !is.na(des$variables[[variable]])
    if (!is.null(domain_variable)) keep <- keep & des$variables[[domain_variable]] %in% TRUE
    sub <- des[keep %in% TRUE, ]
    fit <- svymean(as.formula(paste0("~", variable)), sub, na.rm = TRUE)
    est <- unname(coef(fit)[[1]]); serr <- unname(SE(fit)[[1]])
    base_row(panel, row_order, characteristic, "", "weighted_mean_se", group, des,
             nrow(sub$variables), NA_integer_, est, serr,
             sprintf(paste0("%.", digits, "f (%.", digits, "f)"), est, serr), denominator)
  }))
}

categorical_rows <- function(panel, start_order, characteristic, variable, levels,
                             include_missing = FALSE, denominator) {
  level_values <- c(levels, if (include_missing) NA_character_ else character())
  rbindlist(lapply(seq_along(level_values), function(i) {
    lev <- level_values[[i]]
    rbindlist(lapply(groups, function(group) {
      des <- group_design(group)
      if (is.na(lev)) {
        indicator <- is.na(des$variables[[variable]])
        level_label <- "Missing"
      } else {
        indicator <- !is.na(des$variables[[variable]]) & as.character(des$variables[[variable]]) == lev
        level_label <- lev
      }
      des$variables$.table1_indicator <- as.numeric(indicator)
      fit <- svymean(~.table1_indicator, des, na.rm = TRUE)
      est <- 100 * unname(coef(fit)[[1]]); serr <- 100 * unname(SE(fit)[[1]])
      numerator <- sum(indicator)
      base_row(panel, start_order + i - 1L, characteristic, level_label,
               "n_weighted_percent", group, des, nrow(des$variables), numerator,
               est, serr, sprintf("%s (%.1f)", format(numerator, big.mark = ","), est), denominator)
    }))
  }))
}

missing_rows <- function(panel, row_order, characteristic, variable, denominator) {
  rbindlist(lapply(groups, function(group) {
    des <- group_design(group)
    indicator <- is.na(des$variables[[variable]])
    des$variables$.table1_indicator <- as.numeric(indicator)
    fit <- svymean(~.table1_indicator, des, na.rm = TRUE)
    est <- 100 * unname(coef(fit)[[1]]); serr <- 100 * unname(SE(fit)[[1]])
    numerator <- sum(indicator)
    base_row(panel, row_order, characteristic, "", "missing_n_weighted_percent", group, des,
             nrow(des$variables), numerator, est, serr,
             sprintf("%s (%.1f)", format(numerator, big.mark = ","), est), denominator)
  }))
}

availability_rows <- function(panel, row_order, characteristic, domain_variable) {
  rbindlist(lapply(groups, function(group) {
    des <- group_design(group)
    indicator <- des$variables[[domain_variable]] %in% TRUE
    des$variables$.table1_indicator <- as.numeric(indicator)
    fit <- svymean(~.table1_indicator, des, na.rm = TRUE)
    est <- 100 * unname(coef(fit)[[1]]); serr <- 100 * unname(SE(fit)[[1]])
    numerator <- sum(indicator)
    base_row(panel, row_order, characteristic, "", "availability_n_weighted_percent", group, des,
             nrow(des$variables), numerator, est, serr,
             sprintf("%s (%.1f)", format(numerator, big.mark = ","), est),
             "Frozen exposure-domain group; numerator is the outcome-specific eligible domain")
  }))
}

cohort_n_rows <- rbindlist(lapply(groups, function(group) {
  des <- group_design(group); n <- nrow(des$variables)
  base_row("Cohort structure", 1, "Unweighted participants", "", "unweighted_n", group, des,
           n, n, n, NA_real_, format(n, big.mark = ","), "Frozen exposure-domain group")
}))
exposure_design <- group_design("overall")
share_rows <- rbindlist(lapply(groups, function(group) {
  if (group == "overall") {
    est <- 100; serr <- 0
  } else {
    exposure_design$variables$.table1_indicator <- as.numeric(exposure_design$variables$profile_label == group)
    fit <- svymean(~.table1_indicator, exposure_design)
    est <- 100 * unname(coef(fit)[[1]]); serr <- 100 * unname(SE(fit)[[1]])
  }
  des <- group_design(group)
  base_row("Cohort structure", 2, "Survey-weighted cohort share, %", "",
           "weighted_profile_share_percent", group, des, nrow(des$variables), nrow(des$variables),
           est, serr, sprintf("%.1f", est), "Frozen overall exposure-domain population")
}))

source_table <- rbindlist(list(
  cohort_n_rows,
  share_rows,
  continuous_rows("Demographic and socioeconomic characteristics", 3, "Age, years", "age_years_exam", 1,
                  denominator = "Nonmissing age within the frozen exposure-domain group"),
  categorical_rows("Demographic and socioeconomic characteristics", 4, "Sex", "sex_f",
                   c("Male", "Female"), denominator = "Frozen exposure-domain group"),
  categorical_rows("Demographic and socioeconomic characteristics", 6, "Race and ethnicity", "race_f",
                   c("Mexican American", "Other Hispanic", "Non-Hispanic White",
                     "Non-Hispanic Black", "Non-Hispanic Asian", "Other or multiracial"),
                   denominator = "Frozen exposure-domain group"),
  continuous_rows("Demographic and socioeconomic characteristics", 12,
                  "Family income-to-poverty ratio", "INDFMPIR", 2,
                  denominator = "Participants with nonmissing family income-to-poverty ratio within group"),
  missing_rows("Demographic and socioeconomic characteristics", 13,
               "Family income-to-poverty ratio missing", "INDFMPIR",
               "Frozen exposure-domain group"),
  categorical_rows("Demographic and socioeconomic characteristics", 14, "Household education",
                   "household_education_f",
                   c("Less than 9th grade", "9th-11th grade", "High school/GED",
                     "Some college/AA", "College graduate or above"), include_missing = TRUE,
                   denominator = "Frozen exposure-domain group; missing retained as an explicit category"),
  categorical_rows("Demographic and socioeconomic characteristics", 20, "Examination season", "season_f",
                   c("Nov-Apr", "May-Oct"), denominator = "Frozen exposure-domain group"),
  categorical_rows("Demographic and socioeconomic characteristics", 22, "NHANES cycle", "cycle_f",
                   c("2011-2012", "2013-2014"), denominator = "Frozen exposure-domain group"),
  continuous_rows("Accelerometer monitoring", 24, "Valid monitoring days", "valid_days", 1,
                  denominator = "Participants in the frozen exposure-domain group with curve QC"),
  continuous_rows("Accelerometer monitoring", 25, "Observed 5-min bins in the averaged 24-h curve", "observed_bins", 1,
                  denominator = "Participants in the frozen exposure-domain group with curve QC"),
  continuous_rows("Accelerometer monitoring", 26, "Missing 5-min bins in the averaged 24-h curve", "missing_bins", 2,
                  denominator = "Participants in the frozen exposure-domain group with curve QC"),
  availability_rows("DXA outcome availability and distributions", 27,
                    "Total fat outcome available", "domain_total_fat"),
  continuous_rows("DXA outcome availability and distributions", 28, "Total fat, %", "DXDTOPF", 1,
                  domain_variable = "domain_total_fat",
                  denominator = "Outcome-specific total-fat domain within the frozen exposure-domain group"),
  availability_rows("DXA outcome availability and distributions", 29,
                    "Trunk fat outcome available", "domain_trunk_fat"),
  continuous_rows("DXA outcome availability and distributions", 30, "Trunk fat, %", "DXDTRPF", 1,
                  domain_variable = "domain_trunk_fat",
                  denominator = "Outcome-specific trunk-fat domain within the frozen exposure-domain group")
), use.names = TRUE, fill = TRUE)
source_table[, group_order := match(group, groups)]
setorder(source_table, row_order, group_order)
source_table[, group_order := NULL]
assert_true(nrow(source_table) == 120L, "Unexpected Table 1 source row count")

source_table[, display_characteristic := ifelse(level == "", characteristic,
                                                 paste0(characteristic, ": ", level))]
formatted <- dcast(source_table,
                   panel + row_order + display_characteristic ~ group,
                   value.var = "formatted")
setnames(formatted, "display_characteristic", "Characteristic")
setnames(formatted, groups, unname(group_labels[groups]))
setcolorder(formatted, c("panel", "row_order", "Characteristic", unname(group_labels[groups])))
setorder(formatted, row_order)

outdir <- file.path(root, "results", "manuscript_integration", "v1")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
source_table[, display_characteristic := NULL]
fwrite(source_table, file.path(outdir, "table1_weighted_characteristics_source.csv"), na = "")
fwrite(formatted, file.path(outdir, "table1_weighted_characteristics.csv"), na = "")

profile_share <- source_table[statistic == "weighted_profile_share_percent",
                              setNames(as.list(estimate), group)]
metadata <- list(
  title = "Table 1 | Survey-weighted characteristics of the frozen exposure-discovery cohort",
  generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
  cohort = list(definition = "Participants in the frozen accelerometer exposure domain",
                unweighted_n = as.integer(ct$expected$exposure_n),
                full_mec_design_n = nrow(frame), design_df = degf(full_design)),
  columns = as.list(group_labels),
  profile_weighted_percent = profile_share,
  outcome_specific_denominators = list(total_fat = as.integer(ct$expected$outcome_domains$total_fat),
                                       trunk_fat = as.integer(ct$expected$outcome_domains$trunk_fat)),
  display = list(continuous = "survey-weighted mean (SE)",
                 categorical = "unweighted n (survey-weighted %)",
                 p_values = "not reported by design"),
  survey_design = list(ids = "SDMVPSU", strata = "SDMVSTRA", weights = "WTMEC4YR",
                       multi_cycle_weight = "4-year MEC weight", lonely_psu = "adjust"),
  missing_data = "Variable-specific denominators; education and income-to-poverty missingness shown explicitly; no super-complete-case restriction"
)
write_json(metadata, file.path(outdir, "table1_metadata.json"), auto_unbox = TRUE, pretty = TRUE, na = "null")
table1_notes <- paste0(
  "# Table 1 | Survey-weighted characteristics of the frozen exposure-discovery cohort\n\n",
  "Values are survey-weighted means (SE) for continuous variables and unweighted n ",
  "(survey-weighted %) for categorical variables unless otherwise indicated. Analyses use the ",
  "NHANES 4-year MEC examination weight (`WTMEC4YR`) with masked variance-unit strata and primary ",
  "sampling units. The overall exposure-discovery cohort contains n = 1,830 participants; profile ",
  "columns use the frozen GMM assignments. Total-fat and trunk-fat summaries use their own eligible ",
  "domains (n = 1,630 and n = 1,668, respectively). Missing family income-to-poverty ratio and ",
  "household education are reported explicitly; no super-complete-case restriction was imposed. ",
  "No baseline-comparison P values were calculated."
)
writeLines(table1_notes, file.path(outdir, "table1_caption_and_notes.md"), useBytes = TRUE)
cat("TABLE1_SUBMISSION_BUILD_PASS\n")
