#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[[1]] else ".", mustWork = TRUE)
source(file.path(root, "scripts", "stage10_sensitivity_utils.R"))
x <- stage10_init(root); f <- copy(x$frame)
stopifnot(nrow(f) == 19151L, !anyDuplicated(f$SEQN), all(x$stage10$status == "FROZEN_BEFORE_STAGE10_OUTCOME_MODELS"))

out <- file.path(root, "data_derived", "stage10_logit_nonlinearity")
qc <- file.path(root, "results", "qc", "stage10_logit_nonlinearity")
tab <- file.path(root, "results", "tables")
dir.create(out, recursive = TRUE, showWarnings = FALSE); dir.create(qc, recursive = TRUE, showWarnings = FALSE)

## Natural-spline parameters are determined only from the frozen exposure cohort.
exposure <- f[complete.cases(f[, ..fpc_terms])]
stopifnot(nrow(exposure) == 1830L, all(is.finite(exposure$WTMEC4YR)), all(exposure$WTMEC4YR > 0))
basis_specs <- setNames(lapply(fpc_terms, function(v) make_nonlinear_basis_spec(exposure[[v]], exposure$WTMEC4YR)), fpc_terms)
for (v in fpc_terms) {
  B <- matrix(NA_real_, nrow(f), 2L); ok <- is.finite(f[[v]])
  B[ok, ] <- apply_nonlinear_basis(f[[v]][ok], basis_specs[[v]], v)
  f[, (paste0(v, "_nl", 1:2)) := as.data.table(B)]
}

parameters <- list(
  contract_sha256 = x$contract_sha256,
  exposure_n = nrow(exposure),
  basis = lapply(basis_specs, function(s) list(knots = as.list(s$knots), boundary_knots = as.list(s$bounds),
                                                  projection = lapply(seq_len(nrow(s$projection)), function(i) as.list(s$projection[i, ])),
                                                  retained_residual_columns = as.list(s$keep)))
)
write_yaml(parameters, file.path(qc, "nonlinearity_basis_parameters.yml"))

des_all <- make_stage10_design(f)
stopifnot(nrow(des_all$variables) == 19151L, degf(des_all) == 32L)
logit_coef <- list(); logit_joint <- list(); logit_diag <- list(); logit_models <- list()
nl_tests <- list(); nl_curves <- list(); nl_diag <- list(); nl_models <- list(); nl_joint <- list()

for (nm in names(outcome_specs)) {
  sp <- outcome_specs[[nm]]
  ylog <- paste0(sp$y, "_logit")
  if (any(f[[sp$cc]] & !(is.finite(f[[sp$y]]) & f[[sp$y]] > 0 & f[[sp$y]] < 100), na.rm = TRUE)) stop("Invalid fat percentage for logit: ", nm)
  des_all$variables[[ylog]] <- ifelse(is.finite(des_all$variables[[sp$y]]) & des_all$variables[[sp$y]] > 0 & des_all$variables[[sp$y]] < 100,
                                      qlogis(des_all$variables[[sp$y]] / 100), NA_real_)
  ds <- des_all[des_all$variables[[sp$cc]] %in% TRUE, ]
  form_logit <- as.formula(paste(ylog, "~", full_rhs(x$stage6)))
  mo <- svyglm(form_logit, ds, family = gaussian()); assert_model(mo, paste0("logit_", nm))
  logit_models[[nm]] <- mo
  logit_coef[[nm]] <- extract_terms(mo, fpc_terms, "logit_fat_fraction", nm)
  jt <- wald_terms(mo, fpc_terms); jt[, `:=`(analysis = "logit_fat_fraction", outcome = nm, n_model = nrow(ds$variables))]
  logit_joint[[nm]] <- jt; logit_diag[[nm]] <- model_diag(mo, "logit_fat_fraction", nm)

  for (v in fpc_terms) {
    nl <- paste0(v, "_nl", 1:2)
    form_nl <- as.formula(paste(sp$y, "~", paste(c(fpc_terms, nl, age_term(x$stage6), "race_f", "INDFMPIR", "household_education_f", "season_f", "cycle_f"), collapse = " + ")))
    mn <- svyglm(form_nl, ds, family = gaussian()); assert_model(mn, paste0("nonlinear_", nm, "_", v))
    key <- paste(nm, v, sep = "__"); nl_models[[key]] <- mn
    nt <- wald_terms(mn, nl); nt[, `:=`(analysis = "fpc_nonlinearity", outcome = nm, fpc = v, n_model = nrow(ds$variables))]
    nl_tests[[key]] <- nt
    all_terms <- c(fpc_terms, nl)
    aj <- wald_terms(mn, all_terms); aj[, `:=`(analysis = "flexible_joint_fpc", outcome = nm, nonlinear_fpc = v, n_model = nrow(ds$variables))]
    nl_joint[[key]] <- aj
    nl_diag[[key]] <- model_diag(mn, paste0("nonlinear_", v), nm)

    grid <- weighted_quantile(exposure[[v]], exposure$WTMEC4YR, c(.10, .25, .50, .75, .90))
    Bg <- apply_nonlinear_basis(grid, basis_specs[[v]], v); ref <- 3L
    b <- coef(mn); V <- vcov(mn); df <- mn$df.residual
    rows <- lapply(seq_along(grid), function(i) {
      L <- setNames(rep(0, length(b)), names(b)); L[v] <- grid[i] - grid[ref]
      L[nl] <- Bg[i, ] - Bg[ref, ]
      est <- sum(L * b); se <- sqrt(as.numeric(t(L) %*% V %*% L))
      data.table(outcome = nm, fpc = v, weighted_percentile = c(10,25,50,75,90)[i], fpc_value = grid[i],
                 reference_percentile = 50L, estimate_pp = est, se = se,
                 lower_95 = est + qt(.025, df) * se, upper_95 = est + qt(.975, df) * se, df = df)
    })
    nl_curves[[key]] <- rbindlist(rows)
  }
}

lc <- rbindlist(logit_coef); lc[, p_fdr_bh := p.adjust(p_raw, "BH")]
lj <- rbindlist(logit_joint); lj[, p_holm := p.adjust(p_raw, "holm")]
nt <- rbindlist(nl_tests); nt[, p_fdr_bh := p.adjust(p_raw, "BH")]
nj <- rbindlist(nl_joint); nj[, p_holm_within_target := p.adjust(p_raw, "holm"), by = nonlinear_fpc]
nc <- rbindlist(nl_curves)
dg <- rbindlist(c(logit_diag, nl_diag), fill = TRUE)
fwrite(lc, file.path(tab, "sensitivity_logit_fpca_models.csv"))
fwrite(lj, file.path(tab, "sensitivity_logit_fpca_joint_tests.csv"))
fwrite(nt, file.path(tab, "sensitivity_fpca_nonlinearity_tests.csv"))
fwrite(nj, file.path(tab, "sensitivity_fpca_flexible_joint_tests.csv"))
fwrite(nc, file.path(tab, "sensitivity_fpca_nonlinearity_curves.csv"))
fwrite(dg, file.path(qc, "model_diagnostics.csv"))
saveRDS(list(logit = logit_models, nonlinear = nl_models, basis_specs = basis_specs), file.path(out, "models_and_basis.rds"), compress = "xz")

files <- c(models = file.path(out, "models_and_basis.rds"), logit_coef = file.path(tab, "sensitivity_logit_fpca_models.csv"),
           logit_joint = file.path(tab, "sensitivity_logit_fpca_joint_tests.csv"), nonlinear = file.path(tab, "sensitivity_fpca_nonlinearity_tests.csv"),
           flexible_joint = file.path(tab, "sensitivity_fpca_flexible_joint_tests.csv"), curves = file.path(tab, "sensitivity_fpca_nonlinearity_curves.csv"),
           diagnostics = file.path(qc, "model_diagnostics.csv"), parameters = file.path(qc, "nonlinearity_basis_parameters.yml"))
finalize_manifest(root, qc, "PASS_PENDING_INDEPENDENT_VALIDATION", "logit outcome and one-fPC-at-a-time 3-df natural splines", files, x$contract_sha256)
cat("STAGE10_LOGIT_NONLINEARITY_PASS\n")
