#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[[1]] else ".", mustWork = TRUE)
source(file.path(root, "scripts", "stage4_utils.R"))
suppressPackageStartupMessages({library(data.table); library(yaml)})
cfg <- yaml::read_yaml(file.path(root, "config", "analysis.yml"))
set.seed(cfg$random_seed + 401L)
out <- file.path(root, "data_derived", "stage4_exposure")
qcdir <- file.path(root, "results", "qc", "stage4")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(qcdir, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(file.path(root, "data_derived", "curve_stage3", "pax_person_curve_matrix.rds"))
Y <- unname(obj$curve); key <- as.data.table(obj$key)
mec <- as.data.table(readRDS(file.path(root, "data_derived", "mec_full_frame.rds")))
if (any(grepl("^DX|DXX|fat|trunk|android|gynoid", names(mec), ignore.case = TRUE))) stop("DXA blinding gate failed")
meta <- merge(key, mec[, .(cycle, SEQN, RIAGENDR, SDMVSTRA, SDMVPSU, WTMEC4YR, RIDEXAGM, RIDAGEYR)],
              by = c("cycle", "SEQN"), all.x = TRUE, sort = FALSE)
meta[, input_order__ := match(paste(cycle, SEQN), paste(key$cycle, key$SEQN))]
setorder(meta, input_order__)
meta[, input_order__ := NULL]
stopifnot(nrow(Y) == 1830L, ncol(Y) == 288L, nrow(meta) == nrow(Y), !anyNA(meta[, .(RIAGENDR, SDMVSTRA, SDMVPSU, WTMEC4YR)]))
stopifnot(all(meta$RIDEXAGM >= 144 & meta$RIDEXAGM < 240), all(is.finite(Y)), all(Y >= 0))

# Distribution, traditional timing metrics, and outcome-blind extreme flags.
metrics <- as.data.table(t(apply(Y, 1L, circular_window_metrics)))
metrics <- cbind(meta[, .(cycle, SEQN, RIAGENDR, RIDEXAGM, WTMEC4YR)], metrics)
rz <- function(x) (x - median(x)) / (1.4826 * mad(x, constant = 1) + 1e-12)
metrics[, extreme_curve_metric := abs(rz(mean_mims)) > 4 | abs(rz(max_mims)) > 4 | abs(rz(roughness)) > 4]
fwrite(metrics, file.path(qcdir, "trajectory_metrics.csv"))

design <- fourier_design(288L, as.integer(cfg$stage4$fourier_basis_primary), 24)
smooth_fixed <- function(Z, design, lambda = 0) {
  A <- solve(crossprod(design$B) + lambda * design$R, t(design$B))
  fitted <- (Z %*% t(A)) %*% t(design$B)
  list(fitted=fitted, coords=fitted %*% design$Q, lambda=lambda,
       gcv_table=data.table(lambda=lambda,gcv=NA_real_,df=sum(diag(design$B %*% A)),rmse=sqrt(mean((Z-fitted)^2))),
       effective_df=sum(diag(design$B %*% A)), reconstruction_rmse=sqrt(mean((Z-fitted)^2)))
}
raw_sm <- smooth_fixed(Y, design, 0)
log_sm <- smooth_fixed(log1p(Y), design, 0)
main <- fit_fpca(raw_sm$coords, design$Q, ncomp = 4L)
cat("Pre-alignment variance first 8:", paste(round(main$variance[1:8], 5), collapse = ", "), "\n")
cat("Pre-alignment cumulative first 4:", round(sum(main$variance[1:4]), 5), "\n")
if (sum(main$variance[1:4]) < 0.75) stop("Hard gate: first four fPCs explain <75%")

# Reference-template matching and sign orientation, defined without outcomes.
t <- design$time
template <- cbind(
  high_amplitude = as.numeric(t >= 7 & t < 22),
  early_activity_window = as.numeric(t >= 5 & t < 11) - as.numeric(t >= 18 & t < 24),
  early_activity_peak = as.numeric(t >= 9 & t < 14) - as.numeric(t >= 14 & t < 19),
  prolonged_activity_reduced_rest = as.numeric(t >= 5 & t < 9) + as.numeric(t >= 19 & t < 24) - 0.35 * as.numeric(t >= 11 & t < 16)
)
template <- scale(template, center = TRUE, scale = FALSE)
match_ref <- align_components(template, main$loadings, main$scores)
main$loadings <- match_ref$loadings; main$scores <- match_ref$scores
main$variance <- main$variance[match_ref$assignment]
labels <- colnames(template)
colnames(main$loadings) <- colnames(main$scores) <- labels

# log1p and survey-weighted sensitivity, aligned to the frozen raw-MIMS components.
logfit0 <- fit_fpca(log_sm$coords, design$Q, ncomp = 4L)
logal <- align_components(main$loadings, logfit0$loadings, logfit0$scores)
weighted0 <- fit_fpca(raw_sm$coords, design$Q, weights = meta$WTMEC4YR, ncomp = 4L)
wal <- align_components(main$loadings, weighted0$loadings, weighted0$scores)

stability <- rbindlist(list(
  data.table(comparison = "log1p", component = labels, loading_cor = logal$correlations,
             score_cor = diag(cor(main$scores, logal$scores)), max_subspace_angle_deg = max(subspace_angles(main$loadings, logal$loadings))),
  data.table(comparison = "survey_weighted", component = labels, loading_cor = wal$correlations,
             score_cor = diag(cor(main$scores, wal$scores)), max_subspace_angle_deg = max(subspace_angles(main$loadings, wal$loadings)))
))

# Sex- and cycle-specific fPCA stability.
subgroups <- list(sex_male = which(meta$RIAGENDR == 1), sex_female = which(meta$RIAGENDR == 2),
                  cycle_G = which(meta$cycle == "G"), cycle_H = which(meta$cycle == "H"))
for (nm in names(subgroups)) {
  idx <- subgroups[[nm]]
  sf <- fit_fpca(raw_sm$coords[idx, , drop = FALSE], design$Q, ncomp = 4L)
  al <- align_components(main$loadings, sf$loadings)
  stability <- rbind(stability, data.table(comparison = nm, component = labels,
    loading_cor = al$correlations, score_cor = NA_real_, max_subspace_angle_deg = max(subspace_angles(main$loadings, al$loadings))))
}

# Basis-count sensitivity: neighboring low-rank bases are unpenalized; 25-basis uses GCV penalty.
basis_sens <- rbindlist(lapply(as.integer(unlist(cfg$stage4$fourier_basis_sensitivity)), function(nb) {
  d <- fourier_design(288L, nb, 24); sm <- if (nb == 25L) smooth_fourier_gcv(Y, d) else smooth_fixed(Y, d, 0)
  f <- fit_fpca(sm$coords, d$Q, ncomp = 4L)
  # Scores must be permuted and signed with their loadings.  Passing NULL here
  # makes cor(X, NULL) silently reduce to cor(X), producing a false diagonal 1.
  al <- align_components(main$loadings, f$loadings, f$scores)
  data.table(comparison = paste0("basis_", nb), component = labels, loading_cor = al$correlations,
             score_cor = diag(cor(main$scores, al$scores)), max_subspace_angle_deg = max(subspace_angles(main$loadings, al$loadings)),
             lambda = sm$lambda, effective_df = sm$effective_df)
}))
fwrite(rbind(stability, basis_sens, fill = TRUE), file.path(qcdir, "fpca_sensitivity_stability.csv"))

# PSU-within-stratum bootstrap for fPCA, fixed smoother and blinded input.
Bboot <- as.integer(cfg$stage4$fpca_bootstrap_replicates)
boot <- vector("list", Bboot)
for (b in seq_len(Bboot)) {
  set.seed(cfg$random_seed + 41000L + b)
  idx <- psu_boot_indices(meta)
  bf <- fit_fpca(raw_sm$coords[idx, , drop = FALSE], design$Q, ncomp = 4L)
  al <- align_components(main$loadings, bf$loadings)
  boot[[b]] <- data.table(replicate = b, component = labels, loading_cor = al$correlations,
                          max_subspace_angle_deg = max(subspace_angles(main$loadings, al$loadings)))
}
boot <- rbindlist(boot)
fwrite(boot, file.path(qcdir, "fpca_psu_bootstrap.csv"))

# Scores: unweighted z for GMM, survey-weighted z for later regression.
uz <- scale(main$scores)
wz <- weighted_mean_sd(main$scores, meta$WTMEC4YR)
scores <- cbind(meta, as.data.table(main$scores))
setnames(scores, labels, paste0("fpc_raw_", 1:4))
scores[, paste0("fpc_gmm_z", 1:4) := as.data.table(uz)]
scores[, paste0("fpc_svy_z", 1:4) := as.data.table(wz$z)]
scores[, extreme_fpc_z := apply(abs(uz) > 4, 1L, any)]
fwrite(scores, file.path(out, "fpca_scores.csv"))

effects <- rbindlist(lapply(seq_len(4L), function(j) {
  sdj <- sd(main$scores[, j])
  data.table(component = labels[j], minute_of_day = 0:287 * 5,
             mean_curve = main$mean_curve, loading = main$loadings[, j],
             curve_minus_1sd = main$mean_curve - sdj * main$loadings[, j],
             curve_plus_1sd = main$mean_curve + sdj * main$loadings[, j])
}))
fwrite(effects, file.path(out, "fpca_effect_curves.csv"))
var_tab <- data.table(component_order = 1:4, component = labels,
                      variance_explained = main$variance[1:4], cumulative = cumsum(main$variance[1:4]),
                      original_pc = match_ref$assignment, sign_flip = match_ref$signs < 0,
                      template_correlation = match_ref$correlations)
fwrite(var_tab, file.path(qcdir, "fpca_variance_direction.csv"))
fwrite(raw_sm$gcv_table, file.path(qcdir, "fpca_smoothing_raw.csv"))
fwrite(log_sm$gcv_table, file.path(qcdir, "fpca_smoothing_log1p.csv"))

saveRDS(list(meta = meta, Y = Y, metrics = metrics, design = design, raw_smoothing = raw_sm,
             log_smoothing = log_sm, main = main, log_aligned = logal, weighted_aligned = wal,
             scores = scores, variance_table = var_tab), file.path(out, "stage4_fpca_objects.rds"))
summary <- list(status = "PASS", n = nrow(Y), points = ncol(Y), basis = as.integer(cfg$stage4$fourier_basis_primary),
  smoothing = "unpenalized QR-equivalent Fourier projection", penalty = "none beyond low-rank basis", lambda_raw = raw_sm$lambda,
  effective_df_raw = raw_sm$effective_df, reconstruction_rmse_raw = raw_sm$reconstruction_rmse,
  variance_first4 = as.list(main$variance[1:4]), cumulative_first4 = sum(main$variance[1:4]),
  yeung_reference = list(n = 1814L, variance = c(0.428, 0.244, 0.083, 0.071), cumulative = 0.827),
  extreme_curve_metric_n = sum(metrics$extreme_curve_metric), extreme_fpc_z_n = sum(scores$extreme_fpc_z),
  fpca_bootstrap_replicates = Bboot)
jsonlite::write_json(summary, file.path(qcdir, "stage4_fpca_summary.json"), pretty = TRUE, auto_unbox = TRUE)
cat("Stage 4 fPCA PASS; cumulative first 4 =", round(summary$cumulative_first4, 4), "\n")
