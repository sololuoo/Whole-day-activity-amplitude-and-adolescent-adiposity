#!/usr/bin/env Rscript
args<-commandArgs(trailingOnly=TRUE);root<-normalizePath(if(length(args))args[[1]]else".",mustWork=TRUE)
suppressPackageStartupMessages({library(data.table);library(jsonlite);library(yaml)})
source(file.path(root,"scripts","stage4_utils.R"));source(file.path(root,"scripts","stage5_gmm_utils.R"))
ct<-read_stage5_contract(root);run_freeze_guard(root);qc<-file.path(root,ct$reproducibility$output_directory)
x<-fread(file.path(qc,"gmm_all_candidates_final_audit_v2.csv"));best<-fread(file.path(qc,"gmm_best_eligible_by_G_v2.csv"));dec<-fromJSON(file.path(qc,"stage5_gmm_enhanced_audit_summary.json"))
fmtrow<-function(z) sprintf("| %d | %s | %.1f | %d | %.1f%% | %.1f%% | %.3f | %.3f | %.3f–%.3f | %s |",
  z$G,z$modelName,z$bic,z$min_n,100*z$min_fraction,100*z$min_weighted_fraction,z$mean_max_posterior,z$median_ari,z$q025_ari,z$q975_ari,ifelse(z$final_pass,"yes","no"))
tab<-if(nrow(best))vapply(seq_len(nrow(best)),function(i)fmtrow(best[i]),character(1)) else "| — | — | — | — | — | — | — | — | — | no eligible model |"
old<-yaml::read_yaml(file.path(root,"config","exposure_freeze.yml"))
lines<-c("# Stage 5: enhanced GMM profile and stability audit", "",
  paste0("**Decision:** `",dec$status,"`"), "",
  "## Analysis contract", "",
  "- Input was restricted to frozen standardized fPC1–4 (n=1,830); DXA, BMI, waist and all other health outcomes were prohibited.",
  sprintf("- All 56 combinations (G=2–5 × 14 covariance structures) used %d starts and %d stratified-PSU bootstrap replicates; G=3/4 were primary and G=2/5 diagnostic.",ct$candidates$candidate_random_starts,ct$candidates$psu_bootstrap_replicates),
  "- Continuous fPCs remain the primary evidence. GMM is an outcome-blind visualization/interpretation layer.", "",
  "## Candidate flow", "",
  sprintf("- Converged: %d/56; passed pre-bootstrap gates: %d; passed all gates: %d.",sum(x$converged),sum(x$prebootstrap_pass),sum(x$final_pass)), "",
  "## Best fully eligible model within each G", "",
  "| G | covariance | BIC | min n | min unweighted | min weighted | mean max posterior | median ARI | 95% bootstrap interval | final pass |",
  "|---:|:---:|---:|---:|---:|---:|---:|---:|:---:|:---:|",tab,"",
  "## Frozen-profile consistency", "",
  sprintf("- Original outcome-blind solution: G=%s, covariance=%s, median PSU-bootstrap ARI=%.3f.",old$gmm$classes,old$gmm$covariance_model,old$gmm$median_psu_bootstrap_ari),
  sprintf("- Enhanced audit exact G/covariance agreement: %s; modal classification ARI versus the original fit: %s.",dec$exact_G_and_covariance_agreement_with_original,ifelse(is.null(dec$agreement_with_original_modal_classification_ari),"NA",sprintf("%.3f",dec$agreement_with_original_modal_classification_ari))),
  sprintf("- Chosen model multi-start audit: %d/%d starts were within 2 BIC units of the optimum; minimum/median ARI among those near-optimal starts were %.3f/%.3f. The all-start median ARI was %.3f because inferior local optima were also retained in the audit.",dec$chosen$near_best_start_n,ct$candidates$candidate_random_starts,dec$chosen$near_best_min_ari,dec$chosen$near_best_median_ari,dec$chosen$start_median_ari),
  "- The original freeze files and labels were not modified. Any disagreement is a stop condition, not permission to re-freeze after outcomes were viewed.", "",
  "## Reviewer interpretation", "",
  "- BIC is compared only after prespecified acceptability gates; higher (less negative) BIC is preferred.",
  "- Bootstrap ARI quantifies clustering reproducibility under survey-cluster perturbation and is not used as a survey variance estimator.",
  "- Low lower-tail ARI or posterior uncertainty must be disclosed. Subsequent DXA models should use modal classes only as secondary analyses and include posterior-probability/pseudo-class sensitivity.",
  "- Profile names remain shape-based; no health or adiposity label is permitted.")
writeLines(lines,file.path(qc,"stage5_gmm_analysis_report_v2.md"))
cat("STAGE5_REPORT_PASS\n")
