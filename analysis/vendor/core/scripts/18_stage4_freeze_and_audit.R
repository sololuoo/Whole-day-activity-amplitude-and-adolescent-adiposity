#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[[1]] else ".", mustWork = TRUE)
source(file.path(root, "scripts", "stage4_utils.R"))
suppressPackageStartupMessages({library(data.table); library(yaml); library(jsonlite)})
cfg <- read_yaml(file.path(root, "config", "analysis.yml"))
labs <- read_yaml(file.path(root, "config", "stage4_profile_labels.yml"))
out <- file.path(root, "data_derived", "stage4_exposure")
qc <- file.path(root, "results", "qc", "stage4")
dir.create(qc, recursive = TRUE, showWarnings = FALSE)

fp <- readRDS(file.path(out, "stage4_fpca_objects.rds"))
gm <- readRDS(file.path(out, "stage4_gmm_objects.rds"))
vv <- fread(file.path(qc, "fpca_variance_direction.csv"))
st <- fread(file.path(qc, "fpca_sensitivity_stability.csv"))
bs <- fread(file.path(qc, "fpca_psu_bootstrap.csv"))
gb <- fread(file.path(qc, "gmm_best_by_class_count.csv"))
ps <- fread(file.path(qc, "gmm_profile_summary_unlabeled.csv"))

# Enforce the outcome-blind boundary at freeze time.
forbidden <- "(^DX|DXX|adipos|fat|trunk|android|gynoid|BMI|waist)"
stopifnot(!any(grepl(forbidden, names(fp$meta), ignore.case = TRUE)))
stopifnot(nrow(fp$Y) == 1830L, ncol(fp$Y) == 288L, all(is.finite(fp$Y)), all(fp$Y >= 0))
stopifnot(nrow(fp$scores) == 1830L, length(gm$classification) == 1830L)

# Independent eigen-decomposition cross-check of the SVD fPCA implementation.
xc <- sweep(fp$raw_smoothing$coords, 2L, colMeans(fp$raw_smoothing$coords), "-")
ee <- eigen(crossprod(xc) / nrow(xc), symmetric = TRUE)
eig_load <- fp$design$Q %*% ee$vectors[, 1:4, drop = FALSE]
eig_score <- xc %*% ee$vectors[, 1:4, drop = FALSE]
al <- align_components(fp$main$loadings, eig_load, eig_score)
eig_loading_cor <- al$correlations
eig_score_cor <- diag(cor(fp$main$scores, al$scores))
eig_var <- ee$values / sum(ee$values)
stopifnot(min(eig_loading_cor) > .999999, min(eig_score_cor) > .999999)
stopifnot(max(abs(sort(vv$variance_explained, decreasing = TRUE) - sort(eig_var[1:4], decreasing = TRUE))) < 1e-10)
stopifnot(max(abs(crossprod(fp$main$loadings) - diag(4))) < 1e-10)
stopifnot(max(abs(colMeans(fp$main$scores))) < 1e-10)

# Sensitivity and stability gates, evaluated without outcome data.
basis_rows <- st[comparison %chin% c("basis_7", "basis_11", "basis_25")]
stopifnot(min(basis_rows$loading_cor) > .90, min(basis_rows$score_cor) > .90)
boot_summary <- bs[, .(median_loading_cor = median(loading_cor),
                       q025_loading_cor = quantile(loading_cor, .025),
                       minimum_loading_cor = min(loading_cor)), by = component]
stopifnot(min(boot_summary$median_loading_cor) > .95)
stopifnot(sum(vv$variance_explained) >= cfg$stage4$minimum_cumulative_variance_first4)

# GMM integrity and uncertainty propagation diagnostics.
stopifnot(gm$chosen$G == 3L, gm$chosen$modelName == "VVE")
stopifnot(all(abs(rowSums(gm$posterior) - 1) < 1e-10))
stopifnot(all(max.col(gm$posterior, ties.method = "first") == gm$classification))
chosen <- gb[G == 3L]
stopifnot(chosen$final_pass, chosen$min_n >= cfg$stage4$gmm_min_unweighted_n,
          chosen$min_fraction >= cfg$stage4$gmm_min_unweighted_fraction,
          chosen$min_weighted_fraction >= cfg$stage4$gmm_min_weighted_fraction,
          chosen$mean_max_posterior >= cfg$stage4$gmm_min_mean_max_posterior,
          chosen$median_ari >= cfg$stage4$gmm_min_median_bootstrap_ari)
set.seed(cfg$random_seed + 48000L)
pseudo_ari <- replicate(200L, {
  draw <- apply(gm$posterior, 1L, function(p) sample.int(ncol(gm$posterior), 1L, prob = p))
  adjusted_rand_index(gm$classification, draw)
})
pseudo <- data.table(replicate = seq_along(pseudo_ari), ari_vs_modal = pseudo_ari)
fwrite(pseudo, file.path(qc, "gmm_posterior_pseudoclass_stability.csv"))

# Freeze labels and retain both numeric IDs and descriptive names.
label_map <- data.table(profile_id = as.integer(names(labs$profile_labels)),
                        profile_label = unlist(labs$profile_labels, use.names = FALSE))
stopifnot(identical(sort(label_map$profile_id), sort(unique(gm$classification))))
ps <- merge(ps, label_map, by = "profile_id", all.x = TRUE, sort = FALSE)
fwrite(ps, file.path(qc, "gmm_profile_summary_frozen.csv"))
pa <- fread(file.path(out, "gmm_profile_assignments.csv"))
pa <- merge(pa, label_map, by = "profile_id", all.x = TRUE, sort = FALSE)
pa[, input_order__ := match(paste(cycle, SEQN), paste(fp$meta$cycle, fp$meta$SEQN))]
setorder(pa, input_order__)
pa[, input_order__ := NULL]
fwrite(pa, file.path(out, "gmm_profile_assignments_frozen.csv"))

sha256 <- function(path) {
  z <- system2("sha256sum", normalizePath(path), stdout = TRUE)
  strsplit(z, "[[:space:]]+")[[1]][1]
}
git_commit <- system2("git", c("-C", root, "rev-parse", "HEAD"), stdout = TRUE)
freeze_files <- c(
  stage3_curve = file.path(root, "data_derived", "curve_stage3", "pax_person_curve_matrix.rds"),
  fpca_objects = file.path(out, "stage4_fpca_objects.rds"),
  fpca_scores = file.path(out, "fpca_scores.csv"),
  gmm_objects = file.path(out, "stage4_gmm_objects.rds"),
  gmm_assignments = file.path(out, "gmm_profile_assignments_frozen.csv")
)
hashes <- as.list(vapply(freeze_files, sha256, character(1)))

freeze <- list(
  freeze_status = "FROZEN_OUTCOME_BLIND",
  freeze_date = as.character(Sys.Date()),
  analysis_code_git_commit = git_commit,
  random_seed = cfg$random_seed,
  cohort = list(n = nrow(fp$Y), age_primary = "RIDEXAGM 144-239 months",
                curve_points = ncol(fp$Y)),
  pax_rules = cfg$pax,
  fpca = list(primary_transform = "raw MIMS", primary_basis = 9L,
              primary_smoothing = "unpenalized least-squares Fourier projection (low-rank regularization)",
              sensitivity = "25-basis Fourier with second-derivative penalty selected by pooled GCV; 7/11 unpenalized basis checks",
              retained_components = 4L,
              variance_explained = as.list(setNames(vv$variance_explained, vv$component)),
              cumulative_variance = sum(vv$variance_explained),
              direction_labels = as.list(setNames(vv$component, paste0("fPC", 1:4))),
              yeung_positive_control = list(reference = c(.428, .244, .083, .071), observed = vv$variance_explained),
              independent_eigen_loading_correlation = as.list(eig_loading_cor),
              basis_sensitivity_min_loading_correlation = min(basis_rows$loading_cor),
              basis_sensitivity_min_score_correlation = min(basis_rows$score_cor),
              log1p_is_different_estimand = TRUE),
  gmm = list(classes = 3L, covariance_model = "VVE", bic = chosen$bic,
             median_psu_bootstrap_ari = chosen$median_ari,
             q025_psu_bootstrap_ari = chosen$q025_ari,
             mean_max_posterior = chosen$mean_max_posterior,
             normalized_entropy = chosen$entropy,
             posterior_pseudoclass_median_ari = median(pseudo_ari),
             labels = labs$profile_labels,
             reference_profile_id = labs$reference_profile_id,
             profile_unweighted_fraction = as.list(setNames(ps$unweighted_fraction, ps$profile_id)),
             profile_weighted_fraction = as.list(setNames(ps$weighted_fraction, ps$profile_id))),
  integrity = list(dxa_fields_seen = FALSE, extreme_curves_excluded = FALSE,
                   sha256 = hashes)
)
write_yaml(freeze, file.path(root, "config", "exposure_freeze.yml"))

review <- c(
  "# Stage 4 independent reviewer audit",
  "",
  "## Verdict",
  "PASS WITH DISCLOSURE. The outcome-blind exposure construction is frozen. The 9-basis unpenalized Fourier projection is retained as the primary analysis; the 25-basis GCV-penalized fit is a flexible sensitivity analysis.",
  "",
  "## Independent implementation checks",
  sprintf("- Direct covariance eigendecomposition versus SVD: minimum loading correlation %.8f; minimum score correlation %.8f.", min(eig_loading_cor), min(eig_score_cor)),
  sprintf("- First four fPCs explain %.2f%%; Yeung reference 82.7%%.", 100 * sum(vv$variance_explained)),
  sprintf("- Across 7-, 11-, and 25-basis analyses: minimum aligned loading correlation %.3f and score correlation %.3f.", min(basis_rows$loading_cor), min(basis_rows$score_cor)),
  sprintf("- PSU bootstrap: component-specific median loading correlations range %.3f-%.3f.", min(boot_summary$median_loading_cor), max(boot_summary$median_loading_cor)),
  "",
  "## Required disclosures for manuscript",
  sprintf("- The raw-MIMS and log1p(MIMS) fPCA spaces differ materially (maximum principal angle %.1f degrees); log1p is not a simple robustness replication and must be reported as a scale-dependent alternative estimand.", unique(st[comparison == "log1p", max_subspace_angle_deg])[1]),
  sprintf("- The selected three-class VVE GMM passed the prespecified median ARI gate (%.3f), but its 2.5th percentile ARI was %.3f; categorical profiles therefore remain a translation layer, not the primary exposure.", chosen$median_ari, chosen$q025_ari),
  sprintf("- Posterior pseudo-class draws yielded median ARI %.3f versus modal assignment; outcome models should include posterior-probability sensitivity analysis.", median(pseudo_ari)),
  "- Extreme trajectory/fPC flags were retained. Any later exclusion must be labeled a sensitivity analysis.",
  "- No DXA or adiposity outcome fields were accessed for the decisions above."
)
writeLines(review, file.path(qc, "stage4_final_independent_reviewer_audit.md"), useBytes = TRUE)
write_json(list(status = "PASS_WITH_DISCLOSURE", freeze_file = "config/exposure_freeze.yml",
                min_basis_loading_cor = min(basis_rows$loading_cor),
                min_basis_score_cor = min(basis_rows$score_cor),
                gmm_median_ari = chosen$median_ari,
                posterior_pseudoclass_median_ari = median(pseudo_ari)),
           file.path(qc, "stage4_final_audit_summary.json"), pretty = TRUE, auto_unbox = TRUE)
cat("Stage 4 freeze and independent audit PASS WITH DISCLOSURE\n")
