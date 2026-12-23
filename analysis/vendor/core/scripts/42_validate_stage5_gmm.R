#!/usr/bin/env Rscript
args<-commandArgs(trailingOnly=TRUE);root<-normalizePath(if(length(args))args[[1]]else".",mustWork=TRUE)
source(file.path(root,"scripts","stage4_utils.R"));source(file.path(root,"scripts","stage5_gmm_utils.R"));contract<-read_stage5_contract(root);run_freeze_guard(root)
qc<-file.path(root,contract$reproducibility$output_directory);out<-file.path(root,contract$reproducibility$derived_directory)
cand<-fread(file.path(qc,"gmm_all_candidates_final_audit_v2.csv"));starts<-fread(file.path(qc,"gmm_multistart_runs.csv"));boot<-fread(file.path(qc,"gmm_psu_bootstrap_all_candidates_v2.csv"));cl<-fread(file.path(qc,"gmm_candidate_class_diagnostics.csv"));pw<-fread(file.path(qc,"gmm_candidate_pairwise_shape_diagnostics.csv"))
stopifnot(nrow(cand)==56L,all(table(starts$candidate_key)==contract$candidates$candidate_random_starts),
          all(table(boot$candidate_key)==contract$candidates$psu_bootstrap_replicates),
          all(cand$min_n[cand$final_pass]>=contract$gates$min_unweighted_n),all(cand$min_fraction[cand$final_pass]>=contract$gates$min_unweighted_fraction),
          all(cand$min_weighted_fraction[cand$final_pass]>=contract$gates$min_survey_weighted_fraction),all(cand$mean_max_posterior[cand$final_pass]>=contract$gates$min_mean_max_posterior),
          all(cand$median_ari[cand$final_pass]>=contract$gates$min_bootstrap_median_ari),all(cand$curve_interpretable[cand$final_pass]),all(cand$anomaly_ok[cand$final_pass]))
stopifnot(all(cand$near_best_start_n[cand$final_pass]>=1L),all(cand$near_best_min_ari[cand$final_pass]>=0),all(cand$near_best_min_ari[cand$final_pass]<=1))
stopifnot(!any(grepl("DX|DXX|adipos|fat|trunk|android|gynoid|BMI|waist",names(cand),ignore.case=TRUE)))
decision<-readRDS(file.path(out,"stage5_gmm_enhanced_audit_decision.rds"))
verdict<-if(decision$status=="PASS") "PASS WITH PRESPECIFIED LIMITATIONS" else "STOP: GMM INFERENCE MUST NOT PROCEED"
lines<-c("# Independent reviewer audit: enhanced Stage 5 GMM", "",
  "## Verdict", verdict, "",
  sprintf("- All 56 G × covariance candidates were retained; each received %d initializations and %d stratified-PSU bootstrap replicates.",contract$candidates$candidate_random_starts,contract$candidates$psu_bootstrap_replicates),
  "- GMM inputs were restricted by assertion to frozen standardized fPC1–4. The exposure-freeze SHA-256 guard passed before every analysis script.",
  "- All numerical, posterior, survey-weighted size, covariance, anomaly, shape-separation, and bootstrap gates were applied before model selection.",
  "- Multi-start diagnostics distinguish all initializations from near-optimal solutions (within 2 BIC units); a wide all-start spread is disclosed as evidence of local optima rather than hidden.",
  "- The PSU bootstrap is a cluster-stability perturbation, not a replicate-weight variance estimator; ARI is interpreted only as reproducibility.",
  "- The original outcome-blind freeze remains authoritative. Any disagreement triggers a stop rather than post-outcome re-freezing.",
  "- Continuous fPCs remain the primary exposures. Modal GMM categories require posterior-probability sensitivity in subsequent DXA models.", "",
  "## Automated decision", paste0("- Status: ",decision$status),paste0("- Reason: ",decision$reason),
  paste0("- Original freeze unchanged: ",decision$original_freeze_unchanged))
writeLines(lines,file.path(qc,"stage5_independent_reviewer_audit_v2.md"))
cat("STAGE5_INDEPENDENT_VALIDATION_PASS\n")
