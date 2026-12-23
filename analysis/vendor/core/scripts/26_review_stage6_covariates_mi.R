#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[[1]] else ".", mustWork = TRUE)
source(file.path(root, "scripts", "stage4_utils.R"))
options(stringsAsFactors = FALSE, warn = 1, survey.lonely.psu = "adjust")
suppressPackageStartupMessages({library(data.table); library(yaml); library(survey); library(jsonlite); library(splines)})
gate <- system2("Rscript", c(file.path(root, "scripts", "25_verify_stage6_covariate_mi_freeze.R"), root), stdout = TRUE, stderr = TRUE)
if (!any(grepl("STAGE6_COVARIATE_MI_FREEZE_GATE_PASS", gate, fixed = TRUE))) stop("Stage 6 freeze gate failed")
qc <- file.path(root, "results", "qc", "stage6_covariates_mi")
f <- as.data.table(readRDS(file.path(root, "data_derived", "stage6_covariates_mi", "mec_stage6_encoded_frame.rds")))
mi <- list(total_fat = readRDS(file.path(root, "data_derived", "stage6_covariates_mi", "mi_total_fat.rds")),
           trunk_fat = readRDS(file.path(root, "data_derived", "stage6_covariates_mi", "mi_trunk_fat.rds")))
ct <- read_yaml(file.path(root, "config", "stage6_covariate_mi_contract_2026-08-27.yml"))
checks <- list(); add <- function(name, pass, observed, expected) checks[[length(checks)+1L]] <<- data.table(check=name,pass=isTRUE(pass),observed=as.character(observed),expected=as.character(expected))
add("full_MEC_preserved", nrow(f)==19151L, nrow(f), 19151L)
add("key_unique", anyDuplicated(f[,.(cycle,SEQN)])==0L, anyDuplicated(f[,.(cycle,SEQN)]), 0L)
add("primary_exposures_continuous_only", identical(unlist(ct$primary_exposures), paste0("fpc_svy_z",1:4)), paste(unlist(ct$primary_exposures),collapse=","), paste0("fpc1-fpc4"))
add("GMM_forbidden_in_primary", any(grepl("GMM profile", unlist(ct$forbidden_adjustments), fixed=TRUE)), "listed", "listed")
add("complete_case_counts", sum(f$domain_total_fat_cc)==1496L && sum(f$domain_trunk_fat_cc)==1530L, paste(sum(f$domain_total_fat_cc),sum(f$domain_trunk_fat_cc),sep=","), "1496,1530")
for (nm in names(mi)) {
  obj <- mi[[nm]]; idx <- obj$completed[[1]]$full_row_index
  dom <- if (nm=="total_fat") "domain_total_fat" else "domain_trunk_fat"
  add(paste0(nm,"_m_40"), length(obj$completed)==40L, length(obj$completed), 40L)
  add(paste0(nm,"_domain_rows_exact"), identical(idx, which(f[[dom]] %in% TRUE)), length(idx), sum(f[[dom]]))
  valid <- vapply(obj$completed, function(z) all(z$INDFMPIR>=0 & z$INDFMPIR<=5 & z$household_education %in% 1:5), logical(1))
  add(paste0(nm,"_imputed_values_valid"), all(valid), sum(valid), length(valid))
  unchanged <- vapply(obj$completed, function(z) {
    all(z$INDFMPIR[!is.na(f$INDFMPIR[idx])] == f$INDFMPIR[idx][!is.na(f$INDFMPIR[idx])]) &&
      all(z$household_education[!is.na(f$household_education[idx])] == f$household_education[idx][!is.na(f$household_education[idx])])
  }, logical(1))
  add(paste0(nm,"_observed_covariates_unchanged"), all(unchanged), sum(unchanged), length(unchanged))
}

contract_knots <- as.numeric(unlist(ct$encoding$age$knots)); contract_bounds <- as.numeric(unlist(ct$encoding$age$boundary_knots))
rhs <- ~ fpc_svy_z1 + fpc_svy_z2 + fpc_svy_z3 + fpc_svy_z4 +
  ns(age_years_exam, knots=contract_knots, Boundary.knots=contract_bounds) * sex_f +
  relevel(race_f, ref="Non-Hispanic White") + INDFMPIR + relevel(household_education_f, ref="High school/GED") + season_f + cycle_f
for (nm in c("total_fat","trunk_fat")) {
  flag <- paste0("domain_",nm,"_cc")
  mm <- model.matrix(rhs, data=f[get(flag)==TRUE])
  rank <- qr(mm)$rank; design_df <- 32L
  add(paste0(nm,"_model_matrix_full_rank"), rank==ncol(mm), paste(rank,ncol(mm),sep="/"), "equal")
  add(paste0(nm,"_design_df_exceeds_model_df"), design_df > (rank-1L), paste(design_df,rank-1L,sep=">"), "TRUE")
}
event_path <- file.path(qc,"stage6_mice_logged_events.csv")
events <- if (file.exists(event_path) && file.info(event_path)$size > 0) fread(event_path) else data.table()
fallback <- if (nrow(events)) any(grepl("polr", events$out, ignore.case=TRUE)) else FALSE
add("no_polr_fallback_logged", !fallback, fallback, FALSE)
add("only_expected_cycle_strata_alias",nrow(events)==6400L && all(events$out=="cycle_f2013-2014"),paste(nrow(events),paste(unique(events$out),collapse=";"),sep=":"),"6400:cycle_f2013-2014")
chain_review <- rbindlist(lapply(names(mi),function(nm){
  obj<-mi[[nm]];a<-obj$mids$chainMean
  rbindlist(lapply(c("INDFMPIR","household_education_f","BMXBMI","BMXWAIST"),function(v){
    x<-a[v,,,drop=FALSE][1,,];use<-seq.int(max(1L,nrow(x)-9L),nrow(x));avg<-rowMeans(x[use,,drop=FALSE],na.rm=TRUE)
    slope<-coef(lm(avg~seq_along(avg)))[2];vn<-if(v=="household_education_f")"household_education" else v
    completed<-unlist(lapply(obj$completed,function(z)z[[vn]]))
    data.table(outcome=nm,variable=v,chain_average_tail_slope=slope,slope_over_completed_sd=abs(slope)/sd(completed),tail_first=avg[1],tail_last=avg[length(avg)])
  }))
}))
fwrite(chain_review,file.path(qc,"stage6_mice_chain_reviewer_qc.csv"))
substantive_chain<-chain_review[variable %in% c("INDFMPIR","household_education_f")]
add("MI_substantive_chain_average_drift_small",all(substantive_chain$slope_over_completed_sd<0.01),max(substantive_chain$slope_over_completed_sd),"<0.01 per iteration")
tab <- rbindlist(checks); fwrite(tab,file.path(qc,"stage6_independent_validation.csv"))
verdict <- if (all(tab$pass)) "PASS" else "FAIL"
report <- c("# Stage 6 independent methodology review: covariates, complete cases, and MI contract","",
  paste0("Verdict: **",verdict,"**"),"",sprintf("Checks passed: %d/%d.",sum(tab$pass),nrow(tab)),"",
  "## Reviewer assessment","",
  "- The covariate set was specified without outcome-based variable selection; BMI, waist, activity summaries, and GMM profiles are excluded from the substantive primary model.",
  "- Exact age spline knots and category references are frozen before association modeling, preventing outcome-specific basis drift.",
  "- Complete-case analysis is primary. Outcome-specific 40-fold MI is a missing-data sensitivity analysis and does not impute DXA, PAX trajectories, or fPC scores.",
  "- Survey weight, strata, PSU code, outcome, continuous fPCs, demographic variables, and BMX auxiliaries enter the imputation model. Completed covariates are designed to be inserted back into the full MEC frame before domain subsetting.",
  "- The explicit cycle predictor is exactly aliased with cycle-specific NHANES strata and was dropped by MICE; all logged events contain only that alias, while cycle information remains represented by strata. This was documented and frozen before association modeling.",
  "- The substantive model matrix is full rank and its parameter degrees of freedom remain below the 32 survey design degrees of freedom; residual degrees of freedom will nevertheless be limited and must be reported.",
  "- MI supports a missing-at-random sensitivity analysis conditional on included predictors; it does not resolve non-random DXA/PAX selection, which remains a separate required sensitivity analysis.","",
  "## Statistical risks to carry forward","",
  "- Use design-based Wald F tests for complete-case primary joint tests and Rubin-pooled inference for MI sensitivity.",
  "- Report all four fPC coefficients for both outcomes, including non-significant estimates, with Holm correction for the two joint tests and BH-FDR for the eight component tests.",
  "- Diagnose influential fPC observations, extreme weights, residual heteroscedasticity, and low residual design degrees of freedom; do not change the frozen model in response to p-values.")
writeLines(report,file.path(qc,"stage6_independent_methodology_review.md"),useBytes=TRUE)
write_json(list(status=verdict,checks_passed=sum(tab$pass),checks_total=nrow(tab),total_fat_cc_n=sum(f$domain_total_fat_cc),trunk_fat_cc_n=sum(f$domain_trunk_fat_cc)),file.path(qc,"stage6_validation_summary.json"),pretty=TRUE,auto_unbox=TRUE)
if (!all(tab$pass)) stop("Stage 6 independent validation failed: ",paste(tab[pass==FALSE,check],collapse=", "))
cat("STAGE6_INDEPENDENT_VALIDATION_PASS\n")
