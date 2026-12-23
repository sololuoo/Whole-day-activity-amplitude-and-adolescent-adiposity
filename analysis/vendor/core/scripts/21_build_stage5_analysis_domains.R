#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[[1]] else ".", mustWork = TRUE)
source(file.path(root, "scripts", "stage4_utils.R"))
options(stringsAsFactors = FALSE, warn = 1, survey.lonely.psu = "adjust")
suppressPackageStartupMessages({library(data.table); library(haven); library(yaml); library(survey); library(jsonlite)})
cfg <- read_yaml(file.path(root, "config", "analysis.yml"))
raw <- normalizePath(cfg$raw_dir, mustWork = TRUE)
out <- file.path(root, "data_derived", "stage5_domains")
qc <- file.path(root, "results", "qc", "stage5_domains")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(qc, recursive = TRUE, showWarnings = FALSE)

# Mandatory first analysis gate: frozen exposure files must match SHA-256.
gate <- system2("Rscript", c(file.path(root, "scripts", "19_verify_exposure_freeze.R"), root),
                stdout = TRUE, stderr = TRUE)
if (!any(grepl("EXPOSURE_FREEZE_GATE_PASS", gate, fixed = TRUE))) stop("Exposure freeze gate failed")

mec <- as.data.table(readRDS(file.path(root, "data_derived", "mec_full_frame.rds")))
stopifnot(nrow(mec) == 19151L, anyDuplicated(mec[, .(cycle, SEQN)]) == 0L)

read_module <- function(module, keep) {
  rbindlist(lapply(c("G", "H"), function(cy) {
    z <- as.data.table(read_xpt(file.path(raw, paste0(module, "_", cy, ".XPT"))))
    miss <- setdiff(c("SEQN", keep), names(z))
    if (length(miss)) stop("Missing ", module, " variables in cycle ", cy, ": ", paste(miss, collapse = ", "))
    if (anyDuplicated(z$SEQN)) stop("Duplicate SEQN in ", module, " cycle ", cy)
    z <- z[, c("SEQN", keep), with = FALSE]
    z[, cycle := cy]
    setcolorder(z, c("cycle", "SEQN", keep))
    z
  }), use.names = TRUE)
}

dxx_keep <- c("DXAEXSTS", "DXATRTV", "DXDTOPF", "DXDTRPF")
bmx_keep <- c("BMDSTATS", "BMXBMI", "BMDBMIC", "BMXWAIST", "BMXHT")
dxx <- read_module("DXX", dxx_keep)
bmx <- read_module("BMX", bmx_keep)

scores <- fread(file.path(root, "data_derived", "stage4_exposure", "fpca_scores.csv"))
profiles <- fread(file.path(root, "data_derived", "stage4_exposure", "gmm_profile_assignments_frozen.csv"))
exp_cols <- unlist(cfg$stage5_domains$primary_exposure_columns)
score_keep <- c("cycle", "SEQN", exp_cols, paste0("fpc_raw_", 1:4), "extreme_fpc_z")
if (!all(score_keep %in% names(scores))) stop("Frozen fPC score columns missing")
if (nrow(scores) != 1830L || anyDuplicated(scores[, .(cycle, SEQN)])) stop("Frozen score key gate failed")
profile_keep <- intersect(c("cycle", "SEQN", "profile_id", "profile_label", "max_posterior", "classification_uncertain", paste0("posterior_", 1:3)), names(profiles))
if (nrow(profiles) != 1830L || anyDuplicated(profiles[, .(cycle, SEQN)])) stop("Frozen profile key gate failed")

frame <- merge(mec, dxx, by = c("cycle", "SEQN"), all.x = TRUE, sort = FALSE)
frame <- merge(frame, bmx, by = c("cycle", "SEQN"), all.x = TRUE, sort = FALSE)
frame <- merge(frame, scores[, ..score_keep], by = c("cycle", "SEQN"), all.x = TRUE, sort = FALSE)
frame <- merge(frame, profiles[, ..profile_keep], by = c("cycle", "SEQN"), all.x = TRUE, sort = FALSE)
if (nrow(frame) != nrow(mec) || anyDuplicated(frame[, .(cycle, SEQN)])) stop("Stage 5 one-to-one merge gate failed")
frame[, order__ := match(paste(cycle, SEQN), paste(mec$cycle, mec$SEQN))]
setorder(frame, order__); frame[, order__ := NULL]

frame[, exposure_eligible := eligible_age_primary & complete.cases(.SD), .SDcols = exp_cols]
if (sum(frame$exposure_eligible) != 1830L) stop("Exposure cohort count changed after outcome merge")
frame[, dxa_exam_complete := !is.na(DXAEXSTS) & DXAEXSTS == cfg$stage5_domains$total_fat$valid_exam_status]
frame[, total_fat_value_valid := !is.na(DXDTOPF) & DXDTOPF >= 0 & DXDTOPF <= 100]
frame[, trunk_tissue_valid := !is.na(DXATRTV) & DXATRTV == cfg$stage5_domains$trunk_fat$valid_tissue_code]
frame[, trunk_fat_value_valid := !is.na(DXDTRPF) & DXDTRPF >= 0 & DXDTRPF <= 100]
frame[, domain_total_fat := exposure_eligible & dxa_exam_complete & total_fat_value_valid]
frame[, domain_trunk_fat := exposure_eligible & dxa_exam_complete & trunk_tissue_valid & trunk_fat_value_valid]

# Secondary outcome domains are outcome-specific and are not forced to share a complete-case sample.
frame[, domain_bmi := exposure_eligible & !is.na(BMXBMI) & BMXBMI > 0]
frame[, domain_bmi_category := exposure_eligible & !is.na(BMDBMIC) & BMDBMIC %in% 1:4]
frame[, obesity := fifelse(domain_bmi_category, as.integer(BMDBMIC == cfg$stage5_domains$secondary_body_size$obesity_category_code), NA_integer_)]
frame[, domain_waist_height := exposure_eligible & !is.na(BMXWAIST) & BMXWAIST > 0 & !is.na(BMXHT) & BMXHT > 0]
frame[, waist_height_ratio := fifelse(domain_waist_height, BMXWAIST / BMXHT, NA_real_)]

# Covariate completeness is recorded but is deliberately not part of any outcome domain.
frame[, age_years_exam := RIDEXAGM / 12]
frame[, main_covariates_complete := exposure_eligible & complete.cases(
  age_years_exam, RIAGENDR, RIDRETH3, INDFMPIR, household_education, RIDEXMON, cycle)]
frame[, domain_total_fat_complete_case := domain_total_fat & main_covariates_complete]
frame[, domain_trunk_fat_complete_case := domain_trunk_fat & main_covariates_complete]

design_all <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTMEC4YR,
                        nest = TRUE, data = as.data.frame(frame))
design_exposure <- subset(design_all, exposure_eligible)
design_total <- subset(design_all, domain_total_fat)
design_trunk <- subset(design_all, domain_trunk_fat)
design_bmi <- subset(design_all, domain_bmi)
design_obesity <- subset(design_all, domain_bmi_category)
design_whtr <- subset(design_all, domain_waist_height)

saveRDS(frame, file.path(out, "mec_stage5_analysis_frame.rds"), compress = "xz")
saveRDS(design_all, file.path(out, "mec_stage5_full_design.rds"), compress = "xz")
saveRDS(list(exposure = design_exposure, total_fat = design_total, trunk_fat = design_trunk,
             bmi = design_bmi, obesity = design_obesity, waist_height = design_whtr),
        file.path(out, "stage5_domain_designs.rds"), compress = "xz")

count <- function(flag, label, parent = NA_character_) data.table(stage = label, parent = parent,
  n = sum(frame[[flag]], na.rm = TRUE), weighted_population = sum(frame$WTMEC4YR[frame[[flag]]], na.rm = TRUE))
flow <- rbindlist(list(
  data.table(stage = "full_MEC", parent = NA_character_, n = nrow(frame), weighted_population = sum(frame$WTMEC4YR)),
  count("eligible_age_primary", "age_144_239_months", "full_MEC"),
  count("exposure_eligible", "frozen_exposure_cohort", "age_144_239_months"),
  count("domain_total_fat", "total_fat_domain", "frozen_exposure_cohort"),
  count("domain_trunk_fat", "trunk_fat_domain", "frozen_exposure_cohort"),
  count("domain_bmi", "BMI_domain", "frozen_exposure_cohort"),
  count("domain_bmi_category", "obesity_domain", "frozen_exposure_cohort"),
  count("domain_waist_height", "waist_height_domain", "frozen_exposure_cohort"),
  count("domain_total_fat_complete_case", "total_fat_complete_covariates", "total_fat_domain"),
  count("domain_trunk_fat_complete_case", "trunk_fat_complete_covariates", "trunk_fat_domain")
))
fwrite(flow, file.path(qc, "stage5_domain_flow.csv"))

# Mutually exclusive reasons from the frozen exposure cohort to each primary domain.
ex <- frame[exposure_eligible == TRUE]
exclusion_flow <- rbindlist(list(
  data.table(outcome = "total_fat", reason = "included", n = sum(ex$domain_total_fat),
             weighted_population = sum(ex$WTMEC4YR[ex$domain_total_fat])),
  data.table(outcome = "total_fat", reason = "exam_status_not_complete", n = sum(!ex$dxa_exam_complete),
             weighted_population = sum(ex$WTMEC4YR[!ex$dxa_exam_complete])),
  data.table(outcome = "total_fat", reason = "complete_exam_but_total_value_invalid_or_missing",
             n = sum(ex$dxa_exam_complete & !ex$total_fat_value_valid),
             weighted_population = sum(ex$WTMEC4YR[ex$dxa_exam_complete & !ex$total_fat_value_valid])),
  data.table(outcome = "trunk_fat", reason = "included", n = sum(ex$domain_trunk_fat),
             weighted_population = sum(ex$WTMEC4YR[ex$domain_trunk_fat])),
  data.table(outcome = "trunk_fat", reason = "exam_status_not_complete", n = sum(!ex$dxa_exam_complete),
             weighted_population = sum(ex$WTMEC4YR[!ex$dxa_exam_complete])),
  data.table(outcome = "trunk_fat", reason = "complete_exam_but_trunk_tissue_invalid_or_missing",
             n = sum(ex$dxa_exam_complete & !ex$trunk_tissue_valid),
             weighted_population = sum(ex$WTMEC4YR[ex$dxa_exam_complete & !ex$trunk_tissue_valid])),
  data.table(outcome = "trunk_fat", reason = "complete_valid_trunk_but_value_invalid_or_missing",
             n = sum(ex$dxa_exam_complete & ex$trunk_tissue_valid & !ex$trunk_fat_value_valid),
             weighted_population = sum(ex$WTMEC4YR[ex$dxa_exam_complete & ex$trunk_tissue_valid & !ex$trunk_fat_value_valid]))
))
stopifnot(exclusion_flow[outcome == "total_fat", sum(n)] == nrow(ex),
          exclusion_flow[outcome == "trunk_fat", sum(n)] == nrow(ex))
fwrite(exclusion_flow, file.path(qc, "stage5_primary_domain_exclusion_reasons.csv"))

cov_missing <- rbindlist(lapply(c("age_years_exam", "RIAGENDR", "RIDRETH3", "INDFMPIR", "household_education", "RIDEXMON", "cycle"), function(v) {
  rbindlist(lapply(c("domain_total_fat", "domain_trunk_fat"), function(dom) {
    ii <- frame[[dom]]
    data.table(domain = dom, variable = v, domain_n = sum(ii), missing_n = sum(ii & is.na(frame[[v]])),
               missing_fraction = sum(frame$WTMEC4YR[ii & is.na(frame[[v]])]) / sum(frame$WTMEC4YR[ii]))
  }))
}))
fwrite(cov_missing, file.path(qc, "stage5_main_covariate_missingness.csv"))

domain_counts <- rbindlist(lapply(c("exposure_eligible", "domain_total_fat", "domain_trunk_fat", "domain_bmi", "domain_bmi_category", "domain_waist_height"), function(v) {
  frame[get(v) == TRUE, .(n = .N, weighted_population = sum(WTMEC4YR)), by = .(cycle, RIAGENDR)][, domain := v]
}), fill = TRUE)
setcolorder(domain_counts, c("domain", "cycle", "RIAGENDR", "n", "weighted_population"))
fwrite(domain_counts, file.path(qc, "stage5_domain_counts_by_cycle_sex.csv"))

designs <- list(full_MEC = design_all, exposure = design_exposure, total_fat = design_total,
                trunk_fat = design_trunk, bmi = design_bmi, obesity = design_obesity, waist_height = design_whtr)
design_qc <- rbindlist(lapply(names(designs), function(nm) {
  d <- designs[[nm]]
  data.table(domain = nm, unweighted_n = nrow(d$variables), design_df = degf(d),
             strata_represented = uniqueN(d$variables$SDMVSTRA),
             nested_psu_represented = uniqueN(paste(d$variables$SDMVSTRA, d$variables$SDMVPSU)))
}))
fwrite(design_qc, file.path(qc, "stage5_survey_design_qc.csv"))

outcomes <- list(total_fat = list(design = design_total, formula = ~DXDTOPF),
                 trunk_fat = list(design = design_trunk, formula = ~DXDTRPF),
                 bmi = list(design = design_bmi, formula = ~BMXBMI),
                 waist_height = list(design = design_whtr, formula = ~waist_height_ratio),
                 obesity = list(design = design_obesity, formula = ~obesity))
outcome_summary <- rbindlist(lapply(names(outcomes), function(nm) {
  x <- outcomes[[nm]]; est <- svymean(x$formula, x$design, na.rm = TRUE)
  ci <- confint(est)
  data.table(outcome = nm, n = nrow(x$design$variables), estimate = as.numeric(coef(est))[1],
             se = as.numeric(SE(est))[1], lower_95 = ci[1, 1], upper_95 = ci[1, 2])
}))
fwrite(outcome_summary, file.path(qc, "stage5_weighted_outcome_summary.csv"))

qprobs <- c(0, .01, .05, .25, .5, .75, .95, .99, 1)
qnames <- c("min", "p01", "p05", "p25", "p50", "p75", "p95", "p99", "max")
qrow <- function(x, label) {
  z <- as.data.table(as.list(setNames(as.numeric(quantile(x, qprobs)), qnames)))
  z[, outcome := label]
  setcolorder(z, c("outcome", qnames))
  z
}
quant <- rbindlist(list(
  qrow(frame[domain_total_fat == TRUE, DXDTOPF], "DXDTOPF"),
  qrow(frame[domain_trunk_fat == TRUE, DXDTRPF], "DXDTRPF")
))
fwrite(quant, file.path(qc, "stage5_dxa_unweighted_quantiles.csv"))

manifest <- list(status = "PASS", generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
  exposure_freeze_gate = "PASS", full_mec_n = nrow(frame), exposure_n = sum(frame$exposure_eligible),
  total_fat_domain_n = sum(frame$domain_total_fat), trunk_fat_domain_n = sum(frame$domain_trunk_fat),
  total_fat_complete_covariate_n = sum(frame$domain_total_fat_complete_case),
  trunk_fat_complete_covariate_n = sum(frame$domain_trunk_fat_complete_case),
  survey_lonely_psu = "adjust", full_design_df = degf(design_all), total_fat_design_df = degf(design_total),
  trunk_fat_design_df = degf(design_trunk), primary_exposure = exp_cols,
  domain_construction = "full MEC design first; outcome-specific subset domains",
  regression_models_fitted = FALSE,
  raw_input_sha256 = as.list(setNames(vapply(c(file.path(raw, "DXX_G.XPT"), file.path(raw, "DXX_H.XPT"),
                                                file.path(raw, "BMX_G.XPT"), file.path(raw, "BMX_H.XPT")),
                                           sha256_file, character(1)), c("DXX_G", "DXX_H", "BMX_G", "BMX_H"))),
  derived_output_sha256 = as.list(setNames(vapply(c(file.path(out, "mec_stage5_analysis_frame.rds"),
                                                     file.path(out, "mec_stage5_full_design.rds"),
                                                     file.path(out, "stage5_domain_designs.rds")),
                                                sha256_file, character(1)),
                                              c("analysis_frame", "full_design", "domain_designs"))))
write_yaml(manifest, file.path(qc, "stage5_domain_manifest.yml"))
cat("STAGE5_DOMAIN_BUILD_PASS\n")
