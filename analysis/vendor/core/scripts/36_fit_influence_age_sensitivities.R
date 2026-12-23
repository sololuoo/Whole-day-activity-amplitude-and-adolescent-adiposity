#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[[1]] else ".", mustWork = TRUE)
source(file.path(root, "scripts", "stage10_sensitivity_utils.R"))
x <- stage10_init(root); f <- copy(x$frame)
stopifnot(nrow(f) == 19151L, !anyDuplicated(f$SEQN))

out <- file.path(root, "data_derived", "stage10_influence_age")
qc <- file.path(root, "results", "qc", "stage10_influence_age")
tab <- file.path(root, "results", "tables")
dir.create(out, recursive = TRUE, showWarnings = FALSE); dir.create(qc, recursive = TRUE, showWarnings = FALSE)
des_all <- make_stage10_design(f); stopifnot(degf(des_all) == 32L)
rhs <- full_rhs(x$stage6)
models <- list(); coefs <- list(); joints <- list(); diagnostics <- list(); flags_store <- list()

for (nm in names(outcome_specs)) {
  sp <- outcome_specs[[nm]]; ds <- des_all[des_all$variables[[sp$cc]] %in% TRUE, ]
  primary <- svyglm(as.formula(paste(sp$y, "~", rhs)), ds, family = gaussian())
  assert_model(primary, paste0("influence_reference_", nm))
  if (max(abs(coef(primary)[fpc_terms] - coef(x$primary_models[[nm]])[fpc_terms])) > 1e-12) stop("Primary-model reproduction failure: ", nm)
  mm <- model.matrix(primary); n <- nrow(mm); p <- ncol(mm)
  hv <- hatvalues(primary)
  dbs <- tryCatch(dfbetas(primary), error = function(e) stop("dfbetas unavailable: ", conditionMessage(e)))
  if (!all(fpc_terms %in% colnames(dbs)) || nrow(dbs) != n) stop("Invalid DFBETAS object")
  w <- weights(ds, type = "sampling")
  extreme_fpc <- rowSums(abs(ds$variables[, fpc_terms, drop = FALSE]) > 4, na.rm = TRUE) > 0
  influence_threshold <- 2 / sqrt(n)
  high_influence <- apply(abs(dbs[, fpc_terms, drop = FALSE]), 1, max, na.rm = TRUE) > influence_threshold
  high_leverage <- hv > 2 * p / n
  extreme_weight <- w > as.numeric(quantile(w, .99))
  if (mean(high_influence) > .20) stop("High-influence rule excludes more than 20%; inspect before proceeding")
  flags_store[[nm]] <- data.table(SEQN = ds$variables$SEQN, extreme_fpc = extreme_fpc,
                                  high_fpc_dfbetas = high_influence, high_leverage = high_leverage,
                                  extreme_weight = extreme_weight)
  diagnostics[[nm]] <- data.table(
    outcome = nm, n_reference = n, model_columns = p, residual_df = primary$df.residual,
    extreme_fpc_n = sum(extreme_fpc), high_fpc_dfbetas_n = sum(high_influence),
    high_leverage_n = sum(high_leverage), extreme_weight_n = sum(extreme_weight),
    influence_threshold = influence_threshold, leverage_threshold = 2 * p / n,
    max_hat = max(hv), max_abs_fpc_dfbetas = max(abs(dbs[, fpc_terms, drop = FALSE])),
    weight_p99 = as.numeric(quantile(w, .99)), max_weight_share = max(w) / sum(w),
    overlap_extreme_fpc_influence = sum(extreme_fpc & high_influence),
    overlap_influence_leverage = sum(high_influence & high_leverage),
    overlap_influence_weight = sum(high_influence & extreme_weight))

  variants <- list(exclude_extreme_fpc = extreme_fpc, exclude_high_fpc_dfbetas = high_influence)
  for (an in names(variants)) {
    keep_seqn <- ds$variables$SEQN[!variants[[an]]]
    dsv <- des_all[des_all$variables[[sp$cc]] %in% TRUE & des_all$variables$SEQN %in% keep_seqn, ]
    mo <- svyglm(as.formula(paste(sp$y, "~", rhs)), dsv, family = gaussian()); assert_model(mo, paste(an, nm))
    key <- paste(nm, an, sep = "__"); models[[key]] <- mo
    z <- extract_terms(mo, fpc_terms, an, nm); z[, `:=`(n_reference = n, n_excluded = sum(variants[[an]]), n_model = nrow(dsv$variables))]
    coefs[[key]] <- z
    jt <- wald_terms(mo, fpc_terms); jt[, `:=`(analysis = an, outcome = nm, n_reference = n, n_excluded = sum(variants[[an]]), n_model = nrow(dsv$variables))]
    joints[[key]] <- jt
  }

  ## Integer screening-age sensitivity is a restriction of the frozen exposure cohort.
  screen_flag <- is.finite(des_all$variables$RIDAGEYR) & des_all$variables$RIDAGEYR %in% 12:19
  dsa <- des_all[des_all$variables[[sp$cc]] %in% TRUE & screen_flag, ]
  ma <- svyglm(as.formula(paste(sp$y, "~", rhs)), dsa, family = gaussian()); assert_model(ma, paste0("screen_age_", nm))
  key <- paste(nm, "screen_age_12_19", sep = "__"); models[[key]] <- ma
  z <- extract_terms(ma, fpc_terms, "screen_age_12_19", nm); z[, `:=`(n_reference = n, n_excluded = n - nrow(dsa$variables), n_model = nrow(dsa$variables))]
  coefs[[key]] <- z
  jt <- wald_terms(ma, fpc_terms); jt[, `:=`(analysis = "screen_age_12_19", outcome = nm, n_reference = n, n_excluded = n - nrow(dsa$variables), n_model = nrow(dsa$variables))]
  joints[[key]] <- jt
}

cf <- rbindlist(coefs); cf[, p_fdr_bh := p.adjust(p_raw, "BH"), by = analysis]
pr <- primary_fpc_estimates(x$primary_models); cf <- pr[cf, on = .(outcome, term)]
cf[, `:=`(direction_concordant = sign(estimate) == sign(primary_estimate), absolute_change_pp = abs(estimate - primary_estimate))]
jt <- rbindlist(joints); jt[, p_holm := p.adjust(p_raw, "holm"), by = analysis]
dg <- rbindlist(diagnostics)
fwrite(cf, file.path(tab, "sensitivity_influence_age_fpca_models.csv"))
fwrite(jt, file.path(tab, "sensitivity_influence_age_fpca_joint_tests.csv"))
fwrite(dg, file.path(qc, "influence_diagnostics.csv"))
age_audit <- data.table(
  metric = c("frozen_exposure_n", "screen_age_concordant_exposure_n", "screen_age_11_exam_age_12_excluded_n", "screen_age_12_19_missing_exam_month_and_fpc_n"),
  value = c(f[complete.cases(f[, ..fpc_terms]), .N], f[complete.cases(f[, ..fpc_terms]) & RIDAGEYR %in% 12:19, .N],
            f[complete.cases(f[, ..fpc_terms]) & RIDAGEYR == 11, .N], f[RIDAGEYR %in% 12:19 & is.na(RIDEXAGM) & !complete.cases(f[, ..fpc_terms]), .N])
)
fwrite(age_audit, file.path(qc, "integer_age_scope_audit.csv"))
saveRDS(list(models = models, influence_flags = flags_store), file.path(out, "models_and_flags.rds"), compress = "xz")

files <- c(models = file.path(out, "models_and_flags.rds"), coefficients = file.path(tab, "sensitivity_influence_age_fpca_models.csv"),
           joint = file.path(tab, "sensitivity_influence_age_fpca_joint_tests.csv"), diagnostics = file.path(qc, "influence_diagnostics.csv"),
           age_audit = file.path(qc, "integer_age_scope_audit.csv"))
finalize_manifest(root, qc, "PASS_PENDING_INDEPENDENT_VALIDATION", "extreme fPC, fPC DFBETAS, and screening-age restriction", files, x$contract_sha256)
cat("STAGE10_INFLUENCE_AGE_PASS\n")
