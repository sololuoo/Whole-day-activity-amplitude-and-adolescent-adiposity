#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[[1]] else ".", mustWork = TRUE)
source(file.path(root,"scripts","stage4_utils.R")); source(file.path(root,"scripts","stage5_gmm_utils.R"))
contract <- read_stage5_contract(root); run_freeze_guard(root); inp <- load_gmm_input(root,contract)
X <- inp$X; meta <- inp$meta; qc <- file.path(root,contract$reproducibility$output_directory); out <- file.path(root,contract$reproducibility$derived_directory)
obj <- readRDS(file.path(out,"gmm_candidate_fits_v2.rds")); cand <- fread(file.path(qc,"gmm_all_candidates_v2.csv"))
eligible <- cand[converged==TRUE]
B <- as.integer(contract$candidates$psu_bootstrap_replicates); nstart <- as.integer(contract$candidates$bootstrap_random_starts)
tasks <- CJ(candidate_key=eligible$candidate_key,replicate=seq_len(B),unique=TRUE)
models <- unlist(contract$candidates$covariance_models); seed0 <- as.integer(contract$reproducibility$seed)
worker <- function(ii) {
  task <- tasks[ii]; ref <- obj$fits[[task$candidate_key]]; G <- ref$G; mn <- ref$modelName
  seed <- seed0 + 200000000L + match(task$candidate_key,eligible$candidate_key)*1000L + task$replicate
  set.seed(seed); idx <- psu_boot_indices(meta)
  ms <- fit_multistart(X[idx,,drop=FALSE],G,mn,nstart,seed)
  if (is.null(ms$fit)) return(data.table(candidate_key=task$candidate_key,G=G,modelName=mn,replicate=task$replicate,success=FALSE))
  pa <- predict_ari(ms$fit,X,ref$classification)
  data.table(candidate_key=task$candidate_key,G=G,modelName=mn,replicate=task$replicate,success=TRUE,
             ari=pa$ari,min_predicted_fraction=pa$min_fraction,mean_max_posterior=pa$mean_max_posterior,
             successful_starts=sum(ms$starts$success),best_bic=unname(ms$fit$bic))
}
cpu_cap <- suppressWarnings(as.integer(Sys.getenv("OMP_NUM_THREADS", "1")))
if (!is.finite(cpu_cap) || cpu_cap < 1L) stop("OMP_NUM_THREADS must be a positive integer CPU cap")
cores <- min(cpu_cap, parallel::detectCores(logical=FALSE), nrow(tasks))
cat("GMM_BOOTSTRAP_WORKERS=", cores, "\n", sep = "")
# Preschedule fixed task blocks to avoid spawning one process per replicate;
# explicit task-level seeds preserve reproducibility across worker counts.
res <- parallel::mclapply(seq_len(nrow(tasks)),worker,mc.cores=cores,mc.preschedule=TRUE,mc.set.seed=FALSE)
boot <- rbindlist(res,fill=TRUE); fwrite(boot,file.path(qc,"gmm_psu_bootstrap_all_candidates_v2.csv"))
sm <- boot[,.(bootstrap_success=sum(success),bootstrap_total=.N,bootstrap_success_fraction=mean(success),
  median_ari=if(any(success)) median(ari[success]) else NA_real_,q025_ari=if(any(success)) quantile(ari[success],.025) else NA_real_,
  q975_ari=if(any(success)) quantile(ari[success],.975) else NA_real_,median_min_predicted_fraction=if(any(success)) median(min_predicted_fraction[success]) else NA_real_),
  by=.(candidate_key,G,modelName)]
fwrite(sm,file.path(qc,"gmm_bootstrap_summary_all_candidates_v2.csv"))
cat("STAGE5_BOOTSTRAP_PASS tasks=",nrow(tasks)," success=",sum(boot$success),"\n",sep="")
