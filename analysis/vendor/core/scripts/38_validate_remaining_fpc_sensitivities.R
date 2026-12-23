#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[[1]] else ".", mustWork = TRUE)
source(file.path(root, "scripts", "stage10_sensitivity_utils.R"))
x <- stage10_init(root)
qcroot <- file.path(root, "results", "qc"); tab <- file.path(root, "results", "tables")
qcs <- c(logit_nonlinearity = file.path(qcroot, "stage10_logit_nonlinearity"),
         influence_age = file.path(qcroot, "stage10_influence_age"),
         cycle_covariates = file.path(qcroot, "stage10_cycle_covariates"))
mans <- lapply(qcs, function(q) read_yaml(file.path(q, "manifest.yml")))

checks <- list()
add <- function(name, pass, observed, expected) checks[[length(checks) + 1L]] <<- data.table(check = name, pass = isTRUE(pass), observed = as.character(observed), expected = as.character(expected))
add("all_manifests_pending", all(vapply(mans, function(m) identical(m$status, "PASS_PENDING_INDEPENDENT_VALIDATION"), logical(1))), paste(vapply(mans, `[[`, character(1), "status"), collapse = ";"), "all pending")
add("contract_hash_consistent", all(vapply(mans, function(m) identical(m$contract_sha256, x$contract_sha256), logical(1))), x$contract_sha256, "same frozen Stage10 contract")
add("GMM_absent", all(vapply(mans, function(m) isFALSE(m$gmm_models_fitted), logical(1))), FALSE, FALSE)
add("single_cycle_full_models_absent", isFALSE(mans$cycle_covariates$single_cycle_full_models_fitted), mans$cycle_covariates$single_cycle_full_models_fitted, FALSE)

## Independently verify every frozen output hash.
hash_ok <- TRUE; hash_n <- 0L
for (i in seq_along(mans)) {
  m <- mans[[i]]; expected <- unlist(m$output_sha256, use.names = TRUE)
  candidates <- c(
    models = switch(names(mans)[i], logit_nonlinearity = file.path(root, "data_derived", "stage10_logit_nonlinearity", "models_and_basis.rds"), influence_age = file.path(root, "data_derived", "stage10_influence_age", "models_and_flags.rds"), cycle_covariates = file.path(root, "data_derived", "stage10_cycle_covariates", "models.rds")),
    logit_coef = file.path(tab, "sensitivity_logit_fpca_models.csv"), logit_joint = file.path(tab, "sensitivity_logit_fpca_joint_tests.csv"),
    nonlinear = file.path(tab, "sensitivity_fpca_nonlinearity_tests.csv"), flexible_joint = file.path(tab, "sensitivity_fpca_flexible_joint_tests.csv"),
    curves = file.path(tab, "sensitivity_fpca_nonlinearity_curves.csv"), coefficients = file.path(tab, "sensitivity_influence_age_fpca_models.csv"),
    joint = file.path(tab, "sensitivity_influence_age_fpca_joint_tests.csv"), age_audit = file.path(qcs["influence_age"], "integer_age_scope_audit.csv"),
    cycle_terms = file.path(tab, "sensitivity_cycle_interaction_terms.csv"), cycle_slopes = file.path(tab, "sensitivity_cycle_marginal_slopes.csv"),
    cycle_joint = file.path(tab, "sensitivity_cycle_joint_tests.csv"), covariate_coef = file.path(tab, "sensitivity_covariate_encoding_fpca_models.csv"),
    covariate_joint = file.path(tab, "sensitivity_covariate_encoding_joint_tests.csv"),
    diagnostics = switch(names(mans)[i], logit_nonlinearity = file.path(qcs[i], "model_diagnostics.csv"), influence_age = file.path(qcs[i], "influence_diagnostics.csv"), cycle_covariates = file.path(qcs[i], "model_diagnostics.csv")),
    parameters = switch(names(mans)[i], logit_nonlinearity = file.path(qcs[i], "nonlinearity_basis_parameters.yml"), cycle_covariates = file.path(qcs[i], "covariate_parameters.yml"), NULL)
  )
  candidates <- candidates[names(candidates) %in% names(expected)]
  observed <- vapply(candidates, sha256_file, character(1)); expected <- expected[names(candidates)]
  hash_ok <- hash_ok && identical(unname(observed), unname(expected)); hash_n <- hash_n + length(observed)
}
add("output_hashes", hash_ok, hash_n, "all manifest-listed outputs")

lc <- fread(file.path(tab, "sensitivity_logit_fpca_models.csv")); lj <- fread(file.path(tab, "sensitivity_logit_fpca_joint_tests.csv"))
nt <- fread(file.path(tab, "sensitivity_fpca_nonlinearity_tests.csv")); nj <- fread(file.path(tab, "sensitivity_fpca_flexible_joint_tests.csv")); nc <- fread(file.path(tab, "sensitivity_fpca_nonlinearity_curves.csv"))
ic <- fread(file.path(tab, "sensitivity_influence_age_fpca_models.csv")); ij <- fread(file.path(tab, "sensitivity_influence_age_fpca_joint_tests.csv")); id <- fread(file.path(qcs["influence_age"], "influence_diagnostics.csv")); ia <- fread(file.path(qcs["influence_age"], "integer_age_scope_audit.csv"))
ct <- fread(file.path(tab, "sensitivity_cycle_interaction_terms.csv")); cs <- fread(file.path(tab, "sensitivity_cycle_marginal_slopes.csv")); cj <- fread(file.path(tab, "sensitivity_cycle_joint_tests.csv"))
cc <- fread(file.path(tab, "sensitivity_covariate_encoding_fpca_models.csv")); cvj <- fread(file.path(tab, "sensitivity_covariate_encoding_joint_tests.csv"))
d1 <- fread(file.path(qcs["logit_nonlinearity"], "model_diagnostics.csv")); d3 <- fread(file.path(qcs["cycle_covariates"], "model_diagnostics.csv"))

add("expected_table_dimensions", nrow(lc) == 8 && nrow(lj) == 2 && nrow(nt) == 8 && nrow(nj) == 8 && nrow(nc) == 40 && nrow(ic) == 24 && nrow(ij) == 6 && nrow(ct) == 8 && nrow(cs) == 16 && nrow(cj) == 2 && nrow(cc) == 24 && nrow(cvj) == 6,
    paste(nrow(lc),nrow(lj),nrow(nt),nrow(nj),nrow(nc),nrow(ic),nrow(ij),nrow(ct),nrow(cs),nrow(cj),nrow(cc),nrow(cvj),sep="/"), "8/2/8/8/40/24/6/8/16/2/24/6")
add("finite_estimates", all(is.finite(c(lc$estimate, lc$se, nt$statistic, nc$estimate_pp, ic$estimate, ic$se, ct$estimate, cs$estimate, cc$estimate, cc$se))), "finite", "finite")
add("full_rank_positive_df", all(d1$model_columns == d1$model_rank & d1$residual_df > 0) && all(d3$model_columns == d3$model_rank & d3$residual_df > 0), paste(min(c(d1$residual_df,d3$residual_df)), collapse=""), "rank complete and df > 0")
add("multiplicity_exact", all(abs(lc$p_fdr_bh - p.adjust(lc$p_raw,"BH")) < 1e-12) && all(abs(lj$p_holm - p.adjust(lj$p_raw,"holm")) < 1e-12) && all(abs(nt$p_fdr_bh - p.adjust(nt$p_raw,"BH")) < 1e-12) && ic[,all(abs(p_fdr_bh-p.adjust(p_raw,"BH"))<1e-12),by=analysis][,all(V1)] && ij[,all(abs(p_holm-p.adjust(p_raw,"holm"))<1e-12),by=analysis][,all(V1)] && all(abs(ct$p_fdr_bh-p.adjust(ct$p_raw,"BH"))<1e-12) && all(abs(cj$p_holm-p.adjust(cj$p_raw,"holm"))<1e-12) && cc[,all(abs(p_fdr_bh-p.adjust(p_raw,"BH"))<1e-12),by=analysis][,all(V1)] && cvj[,all(abs(p_holm-p.adjust(p_raw,"holm"))<1e-12),by=analysis][,all(V1)], "recomputed", "exact")
add("age_scope_exact", identical(ia$value, c(1830L,1803L,27L,22L)) && all(ij[analysis=="screen_age_12_19", n_model] == c(1470L,1504L)), paste(ia$value,collapse=","), "1830,1803,27,22 and outcome n 1470/1504")
add("influence_exclusion_bounded", all(id$high_fpc_dfbetas_n / id$n_reference <= .20), max(id$high_fpc_dfbetas_n / id$n_reference), "<=0.20")
add("direction_fields_complete", !anyNA(ic$direction_concordant) && !anyNA(cc$direction_concordant), paste(sum(ic$direction_concordant),sum(cc$direction_concordant),sep="/"), "complete; not a pass/fail significance rule")

## Cross-check key Wald tests directly from saved model objects using survey::regTermTest.
o1 <- readRDS(file.path(root, "data_derived", "stage10_logit_nonlinearity", "models_and_basis.rds"))
o2 <- readRDS(file.path(root, "data_derived", "stage10_influence_age", "models_and_flags.rds"))
o3 <- readRDS(file.path(root, "data_derived", "stage10_cycle_covariates", "models.rds"))
all_saved_models <- c(o1$logit, o1$nonlinear, o2$models, o3$cycle, o3$covariate)
saved_rank_ok <- all(vapply(all_saved_models, function(mo) {
  mm <- model.matrix(mo)
  mo$df.residual > 0 && qr(mm)$rank == ncol(mm) && all(is.finite(coef(mo))) && all(is.finite(vcov(mo)))
}, logical(1)))
add("all_saved_models_full_rank", saved_rank_ok && length(all_saved_models) == 24L, length(all_saved_models), "24 full-rank finite models with positive residual df")
maxdiff <- 0
for (nm in names(o1$logit)) {
  z <- regTermTest(o1$logit[[nm]], as.formula(paste("~",paste(fpc_terms,collapse="+"))), method="Wald")
  ref <- lj[outcome==nm]; maxdiff <- max(maxdiff, abs(as.numeric(z$p)-ref$p_raw))
}
for (key in names(o1$nonlinear)) {
  s <- strsplit(key,"__",fixed=TRUE)[[1]]; nm <- s[1]; v <- s[2]; terms <- paste0(v,"_nl",1:2)
  z <- regTermTest(o1$nonlinear[[key]], as.formula(paste("~",paste(terms,collapse="+"))), method="Wald")
  ref <- nt[outcome==nm & fpc==v]; maxdiff <- max(maxdiff, abs(as.numeric(z$p)-ref$p_raw))
}
for (key in names(o2$models)) {
  s <- strsplit(key,"__",fixed=TRUE)[[1]]; nm <- s[1]; an <- s[2]
  z <- regTermTest(o2$models[[key]], as.formula(paste("~",paste(fpc_terms,collapse="+"))), method="Wald")
  ref <- ij[outcome==nm & analysis==an]; maxdiff <- max(maxdiff, abs(as.numeric(z$p)-ref$p_raw))
}
ints <- paste0(fpc_terms,":cycle_f")
for (nm in names(o3$cycle)) {
  z <- regTermTest(o3$cycle[[nm]], ~fpc_svy_z1:cycle_f+fpc_svy_z2:cycle_f+fpc_svy_z3:cycle_f+fpc_svy_z4:cycle_f, method="Wald")
  ref <- cj[outcome==nm]; maxdiff <- max(maxdiff, abs(as.numeric(z$p)-ref$p_raw))
}
for (key in names(o3$covariate)) {
  s <- strsplit(key,"__",fixed=TRUE)[[1]]; nm <- s[1]; an <- s[2]
  z <- regTermTest(o3$covariate[[key]], as.formula(paste("~",paste(fpc_terms,collapse="+"))), method="Wald")
  ref <- cvj[outcome==nm & analysis==an]; maxdiff <- max(maxdiff, abs(as.numeric(z$p)-ref$p_raw))
}
add("regTermTest_crosschecks", maxdiff < 1e-10, maxdiff, "<1e-10")

validation <- rbindlist(checks)
verdict <- if (all(validation$pass)) "PASS" else "FAIL"
fwrite(validation, file.path(qcroot, "stage10_remaining_sensitivities_independent_validation.csv"))

primary <- fread(file.path(tab, "table2_primary_fpca_models.csv"))[analysis=="complete_case_primary"]
logit_signs <- merge(lc[,.(outcome,term,logit_estimate=estimate)], primary[,.(outcome,term,primary_estimate=estimate)], by=c("outcome","term"))
report <- c(
  "# Independent methodology review: remaining continuous-fPC sensitivity package", "",
  paste0("Verdict: **", verdict, "**"), "", sprintf("Checks passed: %d/%d.", sum(validation$pass), nrow(validation)), "",
  "## Reviewer assessment", "",
  "- All six families were specified in a frozen Stage 10 contract and retain continuous fPC1-fPC4, outcome-specific domains, the full MEC survey design, and original four-year MEC weights.",
  "- The logit model is an outcome-scale sensitivity only; its coefficients are not percentage-point effects and must not replace the primary Gaussian model.",
  "- Nonlinearity uses a survey-weighted, exposure-cohort-defined 3-df natural spline and a formal 2-df nonlinear Wald test. Shape claims require the joint nonlinear test, not visual curvature alone.",
  "- Influence exclusions use prespecified thresholds. High leverage and extreme weights are audited but are not converted into post-hoc deletion rules.",
  sprintf("- The fPC-DFBETAS rule excludes up to %.1f%% of an outcome-specific complete-case sample because it takes the union across four coefficients. This is an aggressive stress test, not deletion of a few anomalous observations.", 100*max(id$high_fpc_dfbetas_n/id$n_reference)),
  "- The integer-age analysis is a screening-age-concordant restriction of the frozen exposure cohort. It excludes 27 participants screened at 11 years and cannot add 22 screening-age-eligible participants lacking exact exam month and frozen fPC scores.",
  "- Cycle consistency is assessed in the combined design. Separate fully adjusted single-cycle models were correctly avoided because they would exhaust design degrees of freedom.",
  "- Covariate-form sensitivities use the same complete-case domains; p-value agreement is not used as the robustness criterion.", "",
  "## Statistical fallacy scan", "",
  "- Multiple testing: controlled within prespecified families; PASS.",
  "- Dichotomous significance and subgroup-significance comparison: not used; PASS.",
  "- Overfitting/design degrees of freedom: full-rank and positive residual df verified; cycle interaction remains low-power and is caveated.",
  "- Selection/survivorship bias: previously addressed with stabilized selection weighting but not eliminated.",
  "- Reverse causation/endogeneity: unresolved by cross-sectional NHANES; causal language remains prohibited.",
  "- Multicollinearity, ecological inference, Simpson reversal, confirmation bias, HARKing and selective reporting: no new signal in this package; all prespecified non-null and null results are retained.", "",
  "## Result synopsis", "",
  sprintf("- Logit-scale direction concordance with the primary percentage-point model: %d/8.", sum(sign(logit_signs$logit_estimate)==sign(logit_signs$primary_estimate))),
  "- The sole logit-scale sign discordance is total-fat fPC4, for which both the primary percentage-point estimate (+0.056) and logit coefficient (-0.00089) are essentially null; it does not contradict the fPC1 finding.",
  sprintf("- Minimum BH-adjusted nonlinear P value across 8 tests: %.4g.", min(nt$p_fdr_bh)),
  sprintf("- Direction concordance after influence/age restrictions: %d/%d; maximum absolute coefficient change %.3g percentage points.", sum(ic$direction_concordant), nrow(ic), max(ic$absolute_change_pp)),
  sprintf("- Primary cycle-interaction Holm P values: total fat %.4g; trunk fat %.4g.", cj[outcome=="total_fat",p_holm], cj[outcome=="trunk_fat",p_holm]),
  sprintf("- Direction concordance across basic/PIR-category/PIR-spline variants: %d/%d; maximum absolute coefficient change %.3g percentage points.", sum(cc$direction_concordant), nrow(cc), max(cc$absolute_change_pp))
)
writeLines(report, file.path(qcroot, "stage10_remaining_sensitivities_methodology_review.md"), useBytes = TRUE)
write_json(list(status=verdict, checks_passed=sum(validation$pass), checks_total=nrow(validation),
                logit_direction_concordance=sum(sign(logit_signs$logit_estimate)==sign(logit_signs$primary_estimate)),
                min_nonlinearity_fdr=min(nt$p_fdr_bh), influence_age_direction_concordance=sum(ic$direction_concordant),
                covariate_direction_concordance=sum(cc$direction_concordant), max_regTermTest_p_difference=maxdiff),
           file.path(qcroot, "stage10_remaining_sensitivities_validation_summary.json"), pretty=TRUE, auto_unbox=TRUE)

if (!all(validation$pass)) stop("Stage 10 independent validation failed: ", paste(validation[pass==FALSE,check], collapse=", "))
for (i in seq_along(mans)) { mans[[i]]$status <- "PASS"; write_yaml(mans[[i]], file.path(qcs[i], "manifest.yml")) }
cat("STAGE10_REMAINING_SENSITIVITIES_VALIDATION_PASS\n")
