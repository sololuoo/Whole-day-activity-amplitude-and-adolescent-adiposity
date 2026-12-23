#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[[1]] else ".", mustWork = TRUE)
source(file.path(root, "scripts", "stage10_sensitivity_utils.R"))
x <- stage10_init(root); f <- copy(x$frame)
stopifnot(nrow(f) == 19151L, !anyDuplicated(f$SEQN))

out <- file.path(root, "data_derived", "stage10_cycle_covariates")
qc <- file.path(root, "results", "qc", "stage10_cycle_covariates")
tab <- file.path(root, "results", "tables")
dir.create(out, recursive = TRUE, showWarnings = FALSE); dir.create(qc, recursive = TRUE, showWarnings = FALSE)

f[, pir_category := cut(INDFMPIR, breaks = c(-Inf, 1, 2, 4, Inf), right = FALSE,
                        labels = c("0-<1", "1-<2", "2-<4", "4-5"))]
f$pir_category <- relevel(factor(f$pir_category, levels = c("0-<1", "1-<2", "2-<4", "4-5")), ref = "1-<2")
exp_pir <- f[complete.cases(f[, ..fpc_terms]) & is.finite(INDFMPIR)]
pir_knots <- weighted_quantile(exp_pir$INDFMPIR, exp_pir$WTMEC4YR, c(1/3, 2/3))
if (any(diff(pir_knots) <= 0) || pir_knots[1] <= 0 || pir_knots[2] >= 5) stop("Invalid PIR spline knots")
write_yaml(list(contract_sha256 = x$contract_sha256, pir_spline_knots = as.list(pir_knots), pir_boundary_knots = list(0, 5),
                exposure_with_observed_pir_n = nrow(exp_pir)), file.path(qc, "covariate_parameters.yml"))

des_all <- make_stage10_design(f); stopifnot(degf(des_all) == 32L)
cycle_models <- list(); cycle_terms <- list(); cycle_slopes <- list(); cycle_joint <- list(); cycle_diag <- list()
cov_models <- list(); cov_coef <- list(); cov_joint <- list(); cov_diag <- list()
ints <- paste0(fpc_terms, ":cycle_f2013-2014")

linear_contrast <- function(model, L, analysis, outcome, fpc, group) {
  b <- coef(model); V <- vcov(model); df <- model$df.residual
  est <- sum(L * b); se <- sqrt(as.numeric(t(L) %*% V %*% L))
  data.table(analysis = analysis, outcome = outcome, fpc = fpc, cycle = group, estimate = est, se = se,
             lower_95 = est + qt(.025, df) * se, upper_95 = est + qt(.975, df) * se,
             p_raw = 2 * pt(abs(est / se), df, lower.tail = FALSE), df = df)
}

for (nm in names(outcome_specs)) {
  sp <- outcome_specs[[nm]]; ds <- des_all[des_all$variables[[sp$cc]] %in% TRUE, ]
  cycle_rhs <- paste(c(sprintf("(%s)*cycle_f", paste(fpc_terms, collapse = " + ")), age_term(x$stage6),
                       "race_f", "INDFMPIR", "household_education_f", "season_f"), collapse = " + ")
  mc <- svyglm(as.formula(paste(sp$y, "~", cycle_rhs)), ds, family = gaussian()); assert_model(mc, paste0("cycle_", nm))
  cycle_models[[nm]] <- mc
  cycle_terms[[nm]] <- extract_terms(mc, ints, "fpc_by_cycle_interaction", nm)
  jj <- wald_terms(mc, ints); jj[, `:=`(analysis = "fpc_by_cycle_interaction", outcome = nm, n_model = nrow(ds$variables))]
  cycle_joint[[nm]] <- jj; cycle_diag[[nm]] <- model_diag(mc, "fpc_by_cycle_interaction", nm)
  for (k in seq_along(fpc_terms)) {
    a <- fpc_terms[k]; it <- ints[k]; L1 <- setNames(rep(0, length(coef(mc))), names(coef(mc))); L1[a] <- 1
    L2 <- L1; L2[it] <- 1
    cycle_slopes[[paste(nm, a, "G")]] <- linear_contrast(mc, L1, "cycle_marginal_slopes", nm, a, "2011-2012")
    cycle_slopes[[paste(nm, a, "H")]] <- linear_contrast(mc, L2, "cycle_marginal_slopes", nm, a, "2013-2014")
  }

  pir_spline <- sprintf("ns(INDFMPIR, knots=c(%s), Boundary.knots=c(0,5))", paste(format(pir_knots, digits = 16), collapse = ","))
  variants <- list(
    basic_adjustment = basic_rhs(x$stage6),
    pir_categorical = full_rhs(x$stage6, pir = "pir_category"),
    pir_spline = full_rhs(x$stage6, pir = pir_spline)
  )
  for (an in names(variants)) {
    mo <- svyglm(as.formula(paste(sp$y, "~", variants[[an]])), ds, family = gaussian()); assert_model(mo, paste(an, nm))
    key <- paste(nm, an, sep = "__"); cov_models[[key]] <- mo
    z <- extract_terms(mo, fpc_terms, an, nm); z[, n_model := nrow(ds$variables)]; cov_coef[[key]] <- z
    jt <- wald_terms(mo, fpc_terms); jt[, `:=`(analysis = an, outcome = nm, n_model = nrow(ds$variables))]; cov_joint[[key]] <- jt
    cov_diag[[key]] <- model_diag(mo, an, nm)
  }
}

ct <- rbindlist(cycle_terms); ct[, p_fdr_bh := p.adjust(p_raw, "BH")]
cs <- rbindlist(cycle_slopes); cs[, p_fdr_bh := p.adjust(p_raw, "BH")]
cj <- rbindlist(cycle_joint); cj[, p_holm := p.adjust(p_raw, "holm")]
cc <- rbindlist(cov_coef); cc[, p_fdr_bh := p.adjust(p_raw, "BH"), by = analysis]
pr <- primary_fpc_estimates(x$primary_models); cc <- pr[cc, on = .(outcome, term)]
cc[, `:=`(direction_concordant = sign(estimate) == sign(primary_estimate), absolute_change_pp = abs(estimate - primary_estimate))]
cvj <- rbindlist(cov_joint); cvj[, p_holm := p.adjust(p_raw, "holm"), by = analysis]
dg <- rbindlist(c(cycle_diag, cov_diag), fill = TRUE)
fwrite(ct, file.path(tab, "sensitivity_cycle_interaction_terms.csv"))
fwrite(cs, file.path(tab, "sensitivity_cycle_marginal_slopes.csv"))
fwrite(cj, file.path(tab, "sensitivity_cycle_joint_tests.csv"))
fwrite(cc, file.path(tab, "sensitivity_covariate_encoding_fpca_models.csv"))
fwrite(cvj, file.path(tab, "sensitivity_covariate_encoding_joint_tests.csv"))
fwrite(dg, file.path(qc, "model_diagnostics.csv"))
saveRDS(list(cycle = cycle_models, covariate = cov_models), file.path(out, "models.rds"), compress = "xz")

files <- c(models = file.path(out, "models.rds"), cycle_terms = file.path(tab, "sensitivity_cycle_interaction_terms.csv"),
           cycle_slopes = file.path(tab, "sensitivity_cycle_marginal_slopes.csv"), cycle_joint = file.path(tab, "sensitivity_cycle_joint_tests.csv"),
           covariate_coef = file.path(tab, "sensitivity_covariate_encoding_fpca_models.csv"),
           covariate_joint = file.path(tab, "sensitivity_covariate_encoding_joint_tests.csv"), diagnostics = file.path(qc, "model_diagnostics.csv"),
           parameters = file.path(qc, "covariate_parameters.yml"))
finalize_manifest(root, qc, "PASS_PENDING_INDEPENDENT_VALIDATION", "cycle consistency and covariate encoding", files, x$contract_sha256,
                  extra = list(single_cycle_full_models_fitted = FALSE))
cat("STAGE10_CYCLE_COVARIATES_PASS\n")
