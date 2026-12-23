suppressPackageStartupMessages({
  library(data.table)
  library(mclust)
  library(yaml)
})

read_stage5_contract <- function(root) {
  p <- file.path(root, "config", "stage5_gmm_contract_v2.yml")
  if (!file.exists(p)) stop("Stage-5 contract missing: ", p)
  z <- yaml::read_yaml(p)
  if (!identical(z$contract_status, "LOCKED_BEFORE_ENHANCED_GMM_AUDIT")) stop("Stage-5 contract is not locked")
  numeric_gates <- c("min_unweighted_fraction","min_unweighted_n","min_survey_weighted_fraction",
    "min_mean_max_posterior","min_covariance_eigenvalue","max_covariance_condition_number",
    "min_bootstrap_median_ari","max_extreme_fpc_fraction_per_class",
    "max_single_person_weight_share_within_class","min_pairwise_fpc_centroid_distance")
  for (nm in numeric_gates) {
    z$gates[[nm]] <- as.numeric(z$gates[[nm]])
    if (length(z$gates[[nm]]) != 1L || !is.finite(z$gates[[nm]])) stop("Invalid numeric gate: ", nm)
  }
  for (nm in names(z$gates$shape_difference_any_of)) z$gates$shape_difference_any_of[[nm]] <- as.numeric(z$gates$shape_difference_any_of[[nm]])
  z$candidates$candidate_random_starts <- as.integer(z$candidates$candidate_random_starts)
  z$candidates$bootstrap_random_starts <- as.integer(z$candidates$bootstrap_random_starts)
  z$candidates$psu_bootstrap_replicates <- as.integer(z$candidates$psu_bootstrap_replicates)
  z$candidates$bootstrap_success_fraction <- as.numeric(z$candidates$bootstrap_success_fraction)
  z
}

run_freeze_guard <- function(root) {
  cmd <- file.path(R.home("bin"), "Rscript")
  script <- file.path(root, "scripts", "19_verify_exposure_freeze.R")
  status <- system2(cmd, c(shQuote(script), shQuote(root)), stdout = TRUE, stderr = TRUE)
  if (!identical(attr(status, "status"), NULL) || !any(grepl("EXPOSURE_FREEZE_GATE_PASS", status, fixed = TRUE))) {
    stop("Exposure freeze hash guard failed: ", paste(status, collapse = " | "))
  }
  invisible(TRUE)
}

load_gmm_input <- function(root, contract) {
  obj <- readRDS(file.path(root, contract$input$object))
  cols <- unlist(contract$input$columns, use.names = FALSE)
  if (!identical(cols, paste0("fpc_gmm_z", 1:4))) stop("Unexpected GMM columns in contract")
  if (!all(cols %in% names(obj$scores))) stop("Frozen fPC score columns missing")
  X <- as.matrix(obj$scores[, ..cols])
  storage.mode(X) <- "double"
  if (nrow(X) != as.integer(contract$input$expected_n) || ncol(X) != 4L || any(!is.finite(X))) stop("GMM input dimension/finite-value gate failed")
  if (max(abs(colMeans(X))) > 1e-8 || max(abs(apply(X, 2L, sd) - 1)) > 1e-6) stop("GMM inputs are not the frozen standardized fPC1-4")
  forbidden <- paste(unlist(contract$input$forbidden_outcome_patterns), collapse = "|")
  if (any(grepl(forbidden, colnames(X), ignore.case = TRUE))) stop("Outcome-like name detected in GMM input")
  if (!all(c("SEQN", "cycle", "WTMEC4YR", "SDMVSTRA", "SDMVPSU") %in% names(obj$meta))) stop("Required survey metadata missing")
  list(obj = obj, X = X, meta = obj$meta)
}

fit_multistart <- function(X, G, model_name, n_starts, seed) {
  rows <- vector("list", n_starts)
  fits <- vector("list", n_starts)
  for (s in seq_len(n_starts)) {
    ss <- as.integer(seed + s)
    set.seed(ss)
    init <- if (s == 1L) NULL else list(hcPairs = hcRandomPairs(X, seed = ss))
    warn <- character()
    fit <- tryCatch(withCallingHandlers(
      Mclust(X, G = G, modelNames = model_name, initialization = init, verbose = FALSE),
      warning = function(w) { warn <<- c(warn, conditionMessage(w)); invokeRestart("muffleWarning") }
    ), error = function(e) e)
    ok <- inherits(fit, "Mclust") && is.finite(fit$bic)
    rows[[s]] <- data.table(G = G, modelName = model_name, start = s, seed = ss,
                            default_start = s == 1L, success = ok,
                            bic = if (ok) unname(fit$bic) else NA_real_,
                            loglik = if (ok) fit$loglik else NA_real_,
                            warning = paste(unique(warn), collapse = " | "),
                            error = if (inherits(fit, "error")) conditionMessage(fit) else "")
    if (ok) fits[[s]] <- fit
  }
  tab <- rbindlist(rows, fill = TRUE)
  if (!any(tab$success)) return(list(fit = NULL, starts = tab))
  best_s <- tab[success == TRUE][which.max(bic), start]
  best_class <- fits[[best_s]]$classification
  tab[, ari_to_best_start := vapply(start, function(j) {
    if (is.null(fits[[j]])) NA_real_ else adjustedRandIndex(best_class, fits[[j]]$classification)
  }, numeric(1))]
  list(fit = fits[[best_s]], starts = tab, best_start = best_s)
}

covariance_diagnostics <- function(fit) {
  sg <- fit$parameters$variance$sigma
  if (is.null(sg)) stop("mclust fit did not expose covariance matrices")
  if (length(dim(sg)) == 2L) sg <- array(rep(sg, fit$G), dim = c(nrow(sg), ncol(sg), fit$G))
  if (length(dim(sg)) != 3L || dim(sg)[3L] != fit$G) stop("Unexpected covariance representation")
  ev <- unlist(lapply(seq_len(fit$G), function(g) eigen(sg[, , g], symmetric = TRUE, only.values = TRUE)$values))
  data.table(min_cov_eigenvalue = min(ev), max_cov_eigenvalue = max(ev),
             max_cov_condition_number = max(vapply(seq_len(fit$G), function(g) kappa(sg[, , g], exact = TRUE), numeric(1))))
}

circular_distance_h <- function(a, b) pmin(abs(a - b), 24 - abs(a - b))

candidate_shape_diagnostics <- function(fit, X, obj, meta, contract) {
  cl <- fit$classification; G <- fit$G; w <- meta$WTMEC4YR
  class_tab <- rbindlist(lapply(seq_len(G), function(g) {
    i <- which(cl == g); wi <- w[i]
    circ <- function(v) {
      a <- 2*pi*v/24
      (atan2(weighted.mean(sin(a), wi), weighted.mean(cos(a), wi)) %% (2*pi))*24/(2*pi)
    }
    data.table(class = g, n = length(i), unweighted_fraction = length(i)/nrow(X),
      weighted_fraction = sum(wi)/sum(w), mean_max_posterior = mean(apply(fit$z[i,,drop=FALSE], 1L, max)),
      extreme_fpc_fraction = mean(apply(abs(X[i,,drop=FALSE]), 1L, max) > 4),
      max_person_weight_share = max(wi)/sum(wi), mean_mims = weighted.mean(obj$metrics$mean_mims[i], wi),
      peak_time_h = circ(obj$metrics$peak_time_h[i]), M10_start_h = circ(obj$metrics$M10_start_h[i]),
      L5_start_h = circ(obj$metrics$L5_start_h[i]), relative_amplitude = weighted.mean(obj$metrics$relative_amplitude[i], wi),
      centroid_h = circ(obj$metrics$circular_centroid_h[i]),
      fpc1 = weighted.mean(X[i,1],wi), fpc2 = weighted.mean(X[i,2],wi),
      fpc3 = weighted.mean(X[i,3],wi), fpc4 = weighted.mean(X[i,4],wi))
  }))
  pairs <- as.data.table(t(combn(seq_len(G), 2L)))
  setnames(pairs, c("class1", "class2"))
  pairs[, `:=`(
    fpc_centroid_distance = sqrt(rowSums((as.matrix(class_tab[class1, paste0("fpc",1:4), with=FALSE]) - as.matrix(class_tab[class2, paste0("fpc",1:4), with=FALSE]))^2)),
    relative_mean_mims_difference = abs(class_tab$mean_mims[class1]-class_tab$mean_mims[class2])/pmax((class_tab$mean_mims[class1]+class_tab$mean_mims[class2])/2, 1e-12),
    peak_difference_h = circular_distance_h(class_tab$peak_time_h[class1], class_tab$peak_time_h[class2]),
    M10_difference_h = circular_distance_h(class_tab$M10_start_h[class1], class_tab$M10_start_h[class2]),
    L5_difference_h = circular_distance_h(class_tab$L5_start_h[class1], class_tab$L5_start_h[class2]),
    centroid_difference_h = circular_distance_h(class_tab$centroid_h[class1], class_tab$centroid_h[class2]),
    relative_amplitude_difference = abs(class_tab$relative_amplitude[class1]-class_tab$relative_amplitude[class2])
  )]
  sh <- contract$gates$shape_difference_any_of
  pairs[, shape_distinct := relative_mean_mims_difference >= sh$relative_mean_mims |
          pmax(peak_difference_h, M10_difference_h, L5_difference_h, centroid_difference_h) >= sh$circular_timing_hours |
          relative_amplitude_difference >= sh$relative_amplitude]
  list(classes = class_tab, pairs = pairs,
       interpretable = all(pairs$shape_distinct) && min(pairs$fpc_centroid_distance) >= contract$gates$min_pairwise_fpc_centroid_distance,
       anomaly_ok = max(class_tab$extreme_fpc_fraction) <= contract$gates$max_extreme_fpc_fraction_per_class &&
         max(class_tab$max_person_weight_share) <= contract$gates$max_single_person_weight_share_within_class)
}

predict_ari <- function(fit, X, reference_class) {
  p <- predict(fit, newdata = X)
  list(ari = adjustedRandIndex(reference_class, p$classification),
       min_fraction = min(tabulate(p$classification, nbins = fit$G))/nrow(X),
       mean_max_posterior = mean(apply(p$z, 1L, max)))
}
