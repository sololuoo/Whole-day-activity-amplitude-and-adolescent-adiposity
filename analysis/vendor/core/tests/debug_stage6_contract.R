#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[[1]] else ".", mustWork = TRUE)
source(file.path(root, "scripts", "stage4_utils.R"))
source(file.path(root, "scripts", "covariate_utils.R"))
options(stringsAsFactors = FALSE, warn = 1, survey.lonely.psu = "adjust")
suppressPackageStartupMessages({
  library(data.table); library(yaml); library(survey); library(mice); library(jsonlite)
})

run_gate <- function(script, token) {
  z <- system2("Rscript", c(file.path(root, "scripts", script), root), stdout = TRUE, stderr = TRUE)
  if (!any(grepl(token, z, fixed = TRUE))) stop("Required gate failed: ", script, "\n", paste(z, collapse = "\n"))
}
run_gate("19_verify_exposure_freeze.R", "EXPOSURE_FREEZE_GATE_PASS")
run_gate("23_verify_stage5_domain_freeze.R", "STAGE5_DOMAIN_FREEZE_GATE_PASS")

out <- file.path(root, "data_derived", "stage6_covariates_mi")
qc <- file.path(root, "results", "qc", "stage6_covariates_mi")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(qc, recursive = TRUE, showWarnings = FALSE)

f <- as.data.table(readRDS(file.path(root, "data_derived", "stage5_domains", "mec_stage5_analysis_frame.rds")))
stopifnot(nrow(f) == 19151L, anyDuplicated(f[, .(cycle, SEQN)]) == 0L)
needed <- c("cycle", "SEQN", "WTMEC4YR", "SDMVPSU", "SDMVSTRA", "exposure_eligible",
            "domain_total_fat", "domain_trunk_fat", "DXDTOPF", "DXDTRPF", "age_years_exam",
            "RIAGENDR", "RIDRETH3", "INDFMPIR", "household_education", "RIDEXMON",
            "BMXBMI", "BMXWAIST", paste0("fpc_svy_z", 1:4))
if (length(miss <- setdiff(needed, names(f)))) stop("Stage 6 missing variables: ", paste(miss, collapse = ", "))

# Range violations are errors, not silently recoded data.
stopifnot(all(is.na(f$INDFMPIR) | (f$INDFMPIR >= 0 & f$INDFMPIR <= 5)),
          all(is.na(f$household_education) | f$household_education %in% 1:5),
          all(is.na(f$RIAGENDR) | f$RIAGENDR %in% 1:2),
          all(is.na(f$RIDRETH3) | f$RIDRETH3 %in% ridreth3_codes),
          all(is.na(f$RIDEXMON) | f$RIDEXMON %in% 1:2),
          all(f$WTMEC4YR > 0, na.rm = TRUE))

age_ref <- f[exposure_eligible == TRUE, age_years_exam]
age_boundary <- round(range(age_ref), 7L)
age_knots <- round(as.numeric(quantile(age_ref, probs = c(1/3, 2/3), names = FALSE, type = 7)), 7L)

f[, sex_f := factor(RIAGENDR, levels = c(1, 2), labels = c("Male", "Female"))]
f[, race_f := encode_ridreth3(RIDRETH3, "Stage 6 RIDRETH3")]
f[, household_education_f := factor(household_education, levels = 1:5,
  labels = c("Less than 9th grade", "9th-11th grade", "High school/GED", "Some college/AA", "College graduate or above"))]
f[, season_f := factor(RIDEXMON, levels = c(1, 2), labels = c("Nov-Apr", "May-Oct"))]
f[, cycle_f := factor(cycle, levels = c("G", "H"), labels = c("2011-2012", "2013-2014"))]
f[, log_WTMEC4YR := log(WTMEC4YR)]
f[, strata_f := factor(SDMVSTRA)]
f[, psu_code_f := factor(SDMVPSU)]

main_cov <- c("age_years_exam", "sex_f", "race_f", "INDFMPIR", "household_education_f", "season_f", "cycle_f")
f[, main_covariates_complete_encoded := complete.cases(.SD), .SDcols = main_cov]
f[, domain_total_fat_cc := domain_total_fat & main_covariates_complete_encoded]
f[, domain_trunk_fat_cc := domain_trunk_fat & main_covariates_complete_encoded]

contract <- list(
  version = "1.1.0-ridreth3-correction",
  status = "FROZEN_BEFORE_ASSOCIATION_MODELS",
  primary_analysis = "complete_case",
  missing_data_sensitivity = "outcome_specific_multiple_imputation",
  primary_exposures = paste0("fpc_svy_z", 1:4),
  outcomes = list(total_fat = "DXDTOPF_percentage_points", trunk_fat = "DXDTRPF_percentage_points"),
  encoding = list(
    age = list(variable = "RIDEXAGM/12", spline = "natural spline, 3 df", knots = age_knots, boundary_knots = age_boundary),
    sex = list(variable = "RIAGENDR", levels = list(`1` = "Male", `2` = "Female"), reference = "Male"),
    race_ethnicity = list(variable = "RIDRETH3", codes = ridreth3_codes, levels = ridreth3_labels, reference = ridreth3_reference, note = "Prespecified six-category RIDRETH3 present in both public DEMO G/H files"),
    pir = list(variable = "INDFMPIR", form = "linear continuous", valid_range = c(0, 5)),
    household_education = list(variable = "max valid DMDHREDU/DMDHSEDU", levels = levels(f$household_education_f), model_form = "five-level indicator; ordered meaning retained, no linear-trend assumption", reference = "High school/GED"),
    season = list(variable = "RIDEXMON", levels = list(`1` = "Nov-Apr", `2` = "May-Oct"), reference = "Nov-Apr"),
    cycle = list(levels = list(G = "2011-2012", H = "2013-2014"), reference = "2011-2012")
  ),
  primary_formula = "outcome ~ fpc_svy_z1 + fpc_svy_z2 + fpc_svy_z3 + fpc_svy_z4 + ns(age_years_exam, knots=frozen, Boundary.knots=frozen)*sex_f + race_f + INDFMPIR + household_education_f + season_f + cycle_f",
  forbidden_adjustments = c("BMI", "BMI-z", "waist", "waist-height ratio", "sleep duration", "MVPA", "total activity", "GMM profile"),
  survey = list(full_mec_n = 19151, weight = "WTMEC4YR", ids = "SDMVPSU", strata = "SDMVSTRA", nest = TRUE, lonely_psu = "adjust", domain_subset_after_design = TRUE),
  multiple_imputation = list(
    m = 40, maxit = 20, base_seed = 20260814,
    domains = list(total_fat = "domain_total_fat", trunk_fat = "domain_trunk_fat"),
    imputed_variables = list(INDFMPIR = "predictive mean matching, donors=5", household_education_f = "proportional-odds logistic", BMXBMI = "predictive mean matching auxiliary", BMXWAIST = "predictive mean matching auxiliary"),
    never_imputed = c("DXA outcomes", "PAX trajectory", "fPC scores", "survey design variables", "age", "sex", "race/ethnicity", "season", "cycle"),
    predictors = c("log MEC weight", "strata", "PSU code", "age", "sex", "race/ethnicity", "season", "cycle", "BMXBMI", "BMXWAIST", "fPC1-fPC4", "outcome"),
    scope = "impute within each observed-outcome domain; insert completed covariates back into full MEC frame before svydesign and domain subset",
    pooling = "Rubin rules; MI is sensitivity analysis"
  ),
  multiplicity = list(joint_fpc_tests_across_two_outcomes = "Holm", component_fpc_tests_across_8_estimates = "Benjamini-Hochberg FDR", confidence_intervals = "unadjusted 95%"),
  interpretation = "cross-sectional association only"
)
contract_path <- file.path(root, "config", "stage6_covariate_mi_contract_2026-08-27.yml")
if (file.exists(contract_path)) {
  if (!identical(read_yaml(contract_path), contract)) stop("ROUNDTRIP_NOT_IDENTICAL")
  cat("STAGE6_CONTRACT_ROUNDTRIP_IDENTICAL\n")
  quit(save = "no", status = 0L)
} else {
  write_yaml(contract, contract_path)
}

make_mi <- function(domain_var, outcome_var, seed) {
  idx <- which(f[[domain_var]] %in% TRUE)
  z <- data.frame(
    full_row_index = idx,
    INDFMPIR = f$INDFMPIR[idx],
    household_education_f = ordered(f$household_education[idx], levels = 1:5),
    BMXBMI = f$BMXBMI[idx], BMXWAIST = f$BMXWAIST[idx],
    outcome = f[[outcome_var]][idx], age_years_exam = f$age_years_exam[idx],
    sex_f = f$sex_f[idx], race_f = f$race_f[idx], season_f = f$season_f[idx], cycle_f = f$cycle_f[idx],
    log_WTMEC4YR = f$log_WTMEC4YR[idx], strata_f = f$strata_f[idx], psu_code_f = f$psu_code_f[idx],
    fpc_svy_z1 = f$fpc_svy_z1[idx], fpc_svy_z2 = f$fpc_svy_z2[idx],
    fpc_svy_z3 = f$fpc_svy_z3[idx], fpc_svy_z4 = f$fpc_svy_z4[idx]
  )
  method <- rep("", ncol(z)); names(method) <- names(z)
  method[c("INDFMPIR", "BMXBMI", "BMXWAIST")] <- "pmm"
  method["household_education_f"] <- "polr"
  pred <- matrix(0L, nrow = ncol(z), ncol = ncol(z), dimnames = list(names(z), names(z)))
  targets <- names(method)[method != ""]
  predictors <- setdiff(names(z), "full_row_index")
  pred[targets, predictors] <- 1L
  diag(pred) <- 0L
  where <- is.na(z)
  where[, method == ""] <- FALSE
  set.seed(seed)
  imp <- mice(z, m = contract$multiple_imputation$m, maxit = contract$multiple_imputation$maxit,
              method = method, predictorMatrix = pred, where = where, donors = 5,
              seed = seed, printFlag = FALSE, polr.to.loggedEvents = TRUE)
  completed <- lapply(seq_len(imp$m), function(i) {
    zz <- complete(imp, i)
    data.frame(full_row_index = zz$full_row_index, INDFMPIR = zz$INDFMPIR,
      household_education = as.integer(zz$household_education_f),
      BMXBMI = zz$BMXBMI, BMXWAIST = zz$BMXWAIST)
  })
  list(domain = domain_var, outcome = outcome_var, seed = seed, mids = imp, completed = completed)
}

mi_total <- make_mi("domain_total_fat", "DXDTOPF", contract$multiple_imputation$base_seed + 101L)
mi_trunk <- make_mi("domain_trunk_fat", "DXDTRPF", contract$multiple_imputation$base_seed + 202L)

saveRDS(f, file.path(out, "mec_stage6_encoded_frame.rds"), compress = "xz")
saveRDS(mi_total, file.path(out, "mi_total_fat.rds"), compress = "xz")
saveRDS(mi_trunk, file.path(out, "mi_trunk_fat.rds"), compress = "xz")

missing_tab <- rbindlist(lapply(list(total_fat = "domain_total_fat", trunk_fat = "domain_trunk_fat"), function(dom) {
  z <- f[get(dom) == TRUE]
  rbindlist(lapply(c("INDFMPIR", "household_education", "BMXBMI", "BMXWAIST"), function(v) data.table(
    variable = v, domain_n = nrow(z), missing_n = sum(is.na(z[[v]])), missing_percent = 100 * mean(is.na(z[[v]])))))
}), idcol = "outcome")
fwrite(missing_tab, file.path(qc, "stage6_missingness_by_outcome.csv"))

mi_distribution <- function(obj, label) {
  obs_idx <- obj$completed[[1]]$full_row_index
  obs <- f[obs_idx]
  rbindlist(lapply(seq_along(obj$completed), function(i) {
    z <- obj$completed[[i]]
    rbindlist(list(
      data.table(outcome = label, imputation = i, variable = "INDFMPIR", mean = mean(z$INDFMPIR), sd = sd(z$INDFMPIR), min = min(z$INDFMPIR), max = max(z$INDFMPIR), imputed_n = sum(is.na(obs$INDFMPIR))),
      data.table(outcome = label, imputation = i, variable = "household_education", mean = mean(z$household_education), sd = sd(z$household_education), min = min(z$household_education), max = max(z$household_education), imputed_n = sum(is.na(obs$household_education)))
    ))
  }))
}
fwrite(rbindlist(list(mi_distribution(mi_total, "total_fat"), mi_distribution(mi_trunk, "trunk_fat"))),
       file.path(qc, "stage6_mi_distribution_qc.csv"))

log_events <- rbindlist(lapply(list(total_fat = mi_total$mids, trunk_fat = mi_trunk$mids), function(x) {
  if (is.null(x$loggedEvents)) return(data.table())
  as.data.table(x$loggedEvents)
}), idcol = "outcome", fill = TRUE)
fwrite(log_events, file.path(qc, "stage6_mice_logged_events.csv"))

chain_qc_one <- function(obj, label) {
  a <- obj$mids$chainMean
  if (is.null(a) || length(dim(a)) != 3L) return(data.table())
  vars <- intersect(c("INDFMPIR", "household_education_f", "BMXBMI", "BMXWAIST"), dimnames(a)[[1]])
  rbindlist(lapply(vars, function(v) {
    x <- a[v, , , drop = FALSE][1, , ]
    if (is.null(dim(x))) x <- matrix(x, ncol = obj$mids$m)
    use <- seq.int(max(1L, nrow(x) - 9L), nrow(x))
    slopes <- apply(x[use, , drop = FALSE], 2, function(y) coef(lm(y ~ seq_along(y)))[2])
    scale_ref <- sd(as.numeric(x[use, , drop = FALSE]), na.rm = TRUE)
    data.table(outcome = label, variable = v, iterations_assessed = length(use),
      max_absolute_tail_slope = max(abs(slopes), na.rm = TRUE),
      slope_over_tail_sd = if (is.finite(scale_ref) && scale_ref > 0) max(abs(slopes), na.rm = TRUE) / scale_ref else 0,
      final_chain_range = diff(range(x[nrow(x), ], na.rm = TRUE)))
  }))
}
fwrite(rbindlist(list(chain_qc_one(mi_total, "total_fat"), chain_qc_one(mi_trunk, "trunk_fat")), fill = TRUE),
       file.path(qc, "stage6_mice_chain_convergence_qc.csv"))

outputs <- c(encoded_frame = file.path(out, "mec_stage6_encoded_frame.rds"),
             mi_total_fat = file.path(out, "mi_total_fat.rds"), mi_trunk_fat = file.path(out, "mi_trunk_fat.rds"))
manifest <- list(status = "PASS", regression_models_fitted = FALSE,
  generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), contract_sha256 = sha256_file(contract_path),
  full_mec_n = nrow(f), total_fat_domain_n = sum(f$domain_total_fat), trunk_fat_domain_n = sum(f$domain_trunk_fat),
  total_fat_cc_n = sum(f$domain_total_fat_cc), trunk_fat_cc_n = sum(f$domain_trunk_fat_cc),
  mi_m = mi_total$mids$m, mi_maxit = mi_total$mids$iteration,
  mice_version = as.character(packageVersion("mice")), survey_version = as.character(packageVersion("survey")),
  output_sha256 = as.list(setNames(vapply(outputs, sha256_file, character(1)), names(outputs))))
write_yaml(manifest, file.path(qc, "stage6_covariate_mi_manifest.yml"))
cat("STAGE6_COVARIATE_MI_BUILD_PASS\n")
