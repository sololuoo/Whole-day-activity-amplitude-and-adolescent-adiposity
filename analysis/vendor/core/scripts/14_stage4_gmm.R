#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[[1]] else ".", mustWork = TRUE)
source(file.path(root, "scripts", "stage4_utils.R"))
suppressPackageStartupMessages({library(data.table); library(yaml); library(mclust)})
cfg <- yaml::read_yaml(file.path(root, "config", "analysis.yml"))
set.seed(cfg$random_seed + 501L)
out <- file.path(root, "data_derived", "stage4_exposure")
qcdir <- file.path(root, "results", "qc", "stage4")
obj <- readRDS(file.path(out, "stage4_fpca_objects.rds"))
meta <- obj$meta
X <- as.matrix(obj$scores[, paste0("fpc_gmm_z", 1:4), with = FALSE])
if (anyNA(X) || ncol(X) != 4L) stop("GMM input gate failed")

classes <- c(cfg$stage4$gmm_candidate_classes_boundary[[1]],
             unlist(cfg$stage4$gmm_candidate_classes_primary),
             cfg$stage4$gmm_candidate_classes_boundary[[2]])
model_names <- mclust.options("emModelNames")
fits <- list(); candidates <- list(); id <- 0L
for (G in classes) for (mn in model_names) {
  id <- id + 1L
  fit <- tryCatch(Mclust(X, G = G, modelNames = mn, verbose = FALSE), error = function(e) NULL)
  if (is.null(fit)) {
    candidates[[id]] <- data.table(G = G, modelName = mn, converged = FALSE)
    next
  }
  cl <- fit$classification; post <- apply(fit$z, 1L, max)
  nclass <- tabulate(cl, nbins = G)
  wprop <- vapply(seq_len(G), function(g) sum(meta$WTMEC4YR[cl == g]) / sum(meta$WTMEC4YR), numeric(1))
  eig_ok <- TRUE
  if (!is.null(fit$parameters$variance$sigma)) {
    sg <- fit$parameters$variance$sigma
    if (length(dim(sg)) == 3L) eig_ok <- all(vapply(seq_len(dim(sg)[3]), function(g) min(eigen(sg[,,g], symmetric=TRUE, only.values=TRUE)$values) > 1e-8, logical(1)))
  }
  pass <- min(nclass) >= cfg$stage4$gmm_min_unweighted_n &&
    min(nclass / nrow(X)) >= cfg$stage4$gmm_min_unweighted_fraction &&
    min(wprop) >= cfg$stage4$gmm_min_weighted_fraction && mean(post) >= cfg$stage4$gmm_min_mean_max_posterior && eig_ok
  key <- paste(G, mn, sep = "_"); fits[[key]] <- fit
  candidates[[id]] <- data.table(G = G, modelName = mn, converged = TRUE, bic = unname(fit$bic), loglik = fit$loglik,
    min_n = min(nclass), min_fraction = min(nclass/nrow(X)), min_weighted_fraction = min(wprop),
    mean_max_posterior = mean(post), median_max_posterior = median(post), entropy = normalized_entropy(fit$z),
    covariance_positive_definite = eig_ok, prebootstrap_pass = pass)
}
cand <- rbindlist(candidates, fill = TRUE)
fwrite(cand, file.path(qcdir, "gmm_all_candidate_models.csv"))

# Best prequalified covariance model for each G; boundary G only diagnoses fit.
best <- cand[prebootstrap_pass == TRUE, .SD[which.max(bic)], by = G]
if (!all(c(3L,4L) %in% best$G)) stop("Neither a qualified 3-class nor 4-class path is available")
Bboot <- as.integer(cfg$stage4$gmm_bootstrap_replicates)
boot_all <- list()
for (g in c(3L,4L)) {
  row <- best[G == g]; ref <- fits[[paste(g, row$modelName, sep = "_")]]
  btab <- vector("list", Bboot)
  for (b in seq_len(Bboot)) {
    set.seed(cfg$random_seed + 52000L + g * 1000L + b)
    idx <- psu_boot_indices(meta)
    bf <- tryCatch(Mclust(X[idx,,drop=FALSE], G = g, modelNames = row$modelName, verbose = FALSE), error=function(e) NULL)
    if (is.null(bf)) {btab[[b]] <- data.table(G=g, replicate=b, success=FALSE); next}
    pred <- predict(bf, newdata = X)
    ari <- adjusted_rand_index(ref$classification, pred$classification)
    btab[[b]] <- data.table(G=g, replicate=b, success=TRUE, ari=ari,
      min_class_fraction=min(tabulate(pred$classification, nbins=g))/nrow(X), mean_max_posterior=mean(apply(pred$z,1,max)))
  }
  boot_all[[as.character(g)]] <- rbindlist(btab, fill=TRUE)
}
boot <- rbindlist(boot_all)
fwrite(boot, file.path(qcdir, "gmm_psu_bootstrap.csv"))
bst <- boot[success == TRUE, .(bootstrap_success = .N, median_ari = median(ari), q025_ari=quantile(ari,.025), q975_ari=quantile(ari,.975)), by=G]
best <- merge(best, bst, by="G", all.x=TRUE)
best[, final_pass := prebootstrap_pass & bootstrap_success >= ceiling(.95 * Bboot) & median_ari >= cfg$stage4$gmm_min_median_bootstrap_ari]
fwrite(best, file.path(qcdir, "gmm_best_by_class_count.csv"))

eligible <- best[G %in% c(3L,4L) & final_pass == TRUE]
if (!nrow(eligible)) {
  jsonlite::write_json(list(status="GMM_FAILED_CONTINUOUS_FPCA_RETAINED", reason="No 3/4-class model passed all gates"),
                       file.path(qcdir,"stage4_gmm_summary.json"), pretty=TRUE, auto_unbox=TRUE)
  quit(status=20L)
}
if (nrow(eligible)==1L) chosen <- eligible else {
  dBIC <- abs(diff(eligible$bic))
  if (dBIC >= 10) chosen <- eligible[which.max(bic)] else if (diff(range(eligible$median_ari)) >= .05) chosen <- eligible[which.max(median_ari)] else chosen <- eligible[which.min(G)]
}
G <- chosen$G; fit <- fits[[paste(G, chosen$modelName, sep="_")]]
cl <- fit$classification

# Relabel classes deterministically by ascending mean amplitude; names are assigned after metric review.
mean_activity <- vapply(seq_len(G), function(g) mean(obj$metrics$mean_mims[cl==g]), numeric(1))
ord <- order(mean_activity); map <- integer(G); map[ord] <- seq_len(G); cl2 <- map[cl]
z2 <- fit$z[, ord, drop=FALSE]
profile <- data.table(meta[,.(cycle,SEQN,RIAGENDR,WTMEC4YR)], profile_id=cl2,
                      max_posterior=apply(z2,1,max), classification_uncertain=apply(z2,1,max)<.70)
for (g in seq_len(G)) profile[, paste0("posterior_",g) := z2[,g]]
fwrite(profile, file.path(out,"gmm_profile_assignments.csv"))

profile_curves <- rbindlist(lapply(seq_len(G), function(g) {
  idx <- which(cl2==g); w <- meta$WTMEC4YR[idx]; w <- w/sum(w)
  mu <- colSums(obj$Y[idx,,drop=FALSE]*w)
  # PSU bootstrap curve CI is not claimed here; weighted SE across people is descriptive only.
  data.table(profile_id=g, minute_of_day=0:287*5, weighted_mean_mims=mu)
}))
fwrite(profile_curves, file.path(out,"gmm_profile_curves.csv"))

profile_summary <- rbindlist(lapply(seq_len(G), function(g) {
  idx <- which(cl2==g); w <- meta$WTMEC4YR[idx]
  circ_mean_h <- function(x, w) {
    a <- 2*pi*x/24
    (atan2(weighted.mean(sin(a),w), weighted.mean(cos(a),w)) %% (2*pi))*24/(2*pi)
  }
  data.table(profile_id=g, n=length(idx), unweighted_fraction=length(idx)/nrow(X), weighted_fraction=sum(w)/sum(meta$WTMEC4YR),
    mean_max_posterior=mean(profile$max_posterior[idx]), median_max_posterior=median(profile$max_posterior[idx]),
    uncertain_fraction=mean(profile$classification_uncertain[idx]),
    mean_mims=weighted.mean(obj$metrics$mean_mims[idx],w), peak_time_h=circ_mean_h(obj$metrics$peak_time_h[idx],w),
    M10_start_h=circ_mean_h(obj$metrics$M10_start_h[idx],w), L5_start_h=circ_mean_h(obj$metrics$L5_start_h[idx],w),
    relative_amplitude=weighted.mean(obj$metrics$relative_amplitude[idx],w), centroid_h=circ_mean_h(obj$metrics$circular_centroid_h[idx],w),
    fpc1=mean(X[idx,1]),fpc2=mean(X[idx,2]),fpc3=mean(X[idx,3]),fpc4=mean(X[idx,4]))
}))
fwrite(profile_summary,file.path(qcdir,"gmm_profile_summary_unlabeled.csv"))
ref_id <- profile_summary[which.max(weighted_fraction),profile_id]
saveRDS(list(chosen=chosen,fit=fit,classification=cl2,posterior=z2,profile=profile,profile_summary=profile_summary,
             profile_curves=profile_curves,reference_profile_id=ref_id,best=best,bootstrap=boot),
        file.path(out,"stage4_gmm_objects.rds"))
jsonlite::write_json(list(status="PASS",chosen_G=G,modelName=chosen$modelName,bic=chosen$bic,median_bootstrap_ari=chosen$median_ari,
  bootstrap_success=chosen$bootstrap_success,reference_profile_id=ref_id,mean_max_posterior=mean(profile$max_posterior),
  entropy=normalized_entropy(z2)),file.path(qcdir,"stage4_gmm_summary.json"),pretty=TRUE,auto_unbox=TRUE)
cat("Stage 4 GMM PASS: G=",G," model=",chosen$modelName," median ARI=",round(chosen$median_ari,3),"\n")
