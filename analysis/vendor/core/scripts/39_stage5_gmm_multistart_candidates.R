#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[[1]] else ".", mustWork = TRUE)
source(file.path(root, "scripts", "stage4_utils.R"))
source(file.path(root, "scripts", "stage5_gmm_utils.R"))
contract <- read_stage5_contract(root); run_freeze_guard(root)
inp <- load_gmm_input(root, contract); X <- inp$X; obj <- inp$obj; meta <- inp$meta
out <- file.path(root, contract$reproducibility$derived_directory)
qc <- file.path(root, contract$reproducibility$output_directory)
dir.create(out, recursive = TRUE, showWarnings = FALSE); dir.create(qc, recursive = TRUE, showWarnings = FALSE)

Gs <- c(unlist(contract$candidates$diagnostic_G), unlist(contract$candidates$primary_G)); Gs <- sort(unique(as.integer(Gs)))
models <- unlist(contract$candidates$covariance_models)
tasks <- CJ(G=Gs,modelName=models,unique=TRUE)
worker <- function(k) {
  G <- tasks$G[k]; mn <- tasks$modelName[k]; key <- paste(G, mn, sep = "_")
  ms <- fit_multistart(X, G, mn, as.integer(contract$candidates$candidate_random_starts),
                       as.integer(contract$reproducibility$seed + 100000L*G + 1000L*match(mn,models)))
  st <- ms$starts; st[, candidate_key := key]
  if (is.null(ms$fit)) return(list(starts=st,candidate=data.table(candidate_key=key,G=G,modelName=mn,converged=FALSE),fit=NULL,classes=NULL,pairs=NULL))
  fit <- ms$fit; cl <- fit$classification; zmax <- apply(fit$z,1L,max)
  ncl <- tabulate(cl, nbins=G); wp <- vapply(seq_len(G), function(g) sum(meta$WTMEC4YR[cl==g])/sum(meta$WTMEC4YR), numeric(1))
  cv <- covariance_diagnostics(fit); shp <- candidate_shape_diagnostics(fit,X,obj,meta,contract)
  class_tab <- copy(shp$classes)[, `:=`(candidate_key=key,G=G,modelName=mn)]
  pair_tab <- copy(shp$pairs)[, `:=`(candidate_key=key,G=G,modelName=mn)]
  gate_n <- min(ncl)>=contract$gates$min_unweighted_n
  gate_fraction <- min(ncl/nrow(X))>=contract$gates$min_unweighted_fraction
  gate_weighted <- min(wp)>=contract$gates$min_survey_weighted_fraction
  gate_posterior <- mean(zmax)>=contract$gates$min_mean_max_posterior
  gate_eigen <- cv$min_cov_eigenvalue>=contract$gates$min_covariance_eigenvalue
  gate_condition <- cv$max_cov_condition_number<=contract$gates$max_covariance_condition_number
  gate_shape <- isTRUE(shp$interpretable); gate_anomaly <- isTRUE(shp$anomaly_ok)
  pre <- all(gate_n,gate_fraction,gate_weighted,gate_posterior,gate_eigen,gate_condition,gate_shape,gate_anomaly)
  succ <- st[success==TRUE]
  candidate <- data.table(candidate_key=key,G=G,modelName=mn,converged=TRUE,bic=unname(fit$bic),loglik=fit$loglik,
    best_start=ms$best_start,successful_starts=nrow(succ),start_bic_range=diff(range(succ$bic)),
    start_median_ari=median(succ$ari_to_best_start,na.rm=TRUE),
    min_n=min(ncl),min_fraction=min(ncl/nrow(X)),min_weighted_fraction=min(wp),mean_max_posterior=mean(zmax),
    median_max_posterior=median(zmax),entropy=normalized_entropy(fit$z),cv,
    gate_min_n=gate_n,gate_min_fraction=gate_fraction,gate_min_weighted_fraction=gate_weighted,
    gate_mean_max_posterior=gate_posterior,gate_covariance_eigenvalue=gate_eigen,
    gate_covariance_condition=gate_condition,curve_interpretable=gate_shape,anomaly_ok=gate_anomaly,prebootstrap_pass=pre)
  list(starts=st,candidate=candidate,fit=fit,classes=class_tab,pairs=pair_tab)
}
cores <- min(16L,parallel::detectCores(logical=FALSE),nrow(tasks))
res <- parallel::mclapply(seq_len(nrow(tasks)),worker,mc.cores=cores,mc.preschedule=FALSE,mc.set.seed=FALSE)
all_starts <- lapply(res,`[[`,"starts"); all_candidates <- lapply(res,`[[`,"candidate")
class_tabs <- Filter(Negate(is.null),lapply(res,`[[`,"classes")); pair_tabs <- Filter(Negate(is.null),lapply(res,`[[`,"pairs"))
fits <- lapply(res,`[[`,"fit"); names(fits) <- tasks[,paste(G,modelName,sep="_")]; fits <- Filter(Negate(is.null),fits)
fwrite(rbindlist(all_starts,fill=TRUE),file.path(qc,"gmm_multistart_runs.csv"))
fwrite(rbindlist(all_candidates,fill=TRUE),file.path(qc,"gmm_all_candidates_v2.csv"))
fwrite(rbindlist(class_tabs,fill=TRUE),file.path(qc,"gmm_candidate_class_diagnostics.csv"))
fwrite(rbindlist(pair_tabs,fill=TRUE),file.path(qc,"gmm_candidate_pairwise_shape_diagnostics.csv"))
saveRDS(list(fits=fits,contract=contract,input_columns=colnames(X)),file.path(out,"gmm_candidate_fits_v2.rds"),compress="xz")
cat("STAGE5_CANDIDATES_PASS candidates=",length(fits)," prequalified=",sum(rbindlist(all_candidates,fill=TRUE)$prebootstrap_pass %in% TRUE),"\n",sep="")
