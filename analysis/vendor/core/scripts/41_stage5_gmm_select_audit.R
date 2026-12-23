#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly=TRUE); root <- normalizePath(if(length(args)) args[[1]] else ".",mustWork=TRUE)
source(file.path(root,"scripts","stage4_utils.R")); source(file.path(root,"scripts","stage5_gmm_utils.R"))
suppressPackageStartupMessages(library(jsonlite)); contract<-read_stage5_contract(root); run_freeze_guard(root); inp<-load_gmm_input(root,contract)
qc<-file.path(root,contract$reproducibility$output_directory); out<-file.path(root,contract$reproducibility$derived_directory)
cand<-fread(file.path(qc,"gmm_all_candidates_v2.csv")); bs<-fread(file.path(qc,"gmm_bootstrap_summary_all_candidates_v2.csv"))
starts<-fread(file.path(qc,"gmm_multistart_runs.csv"))
start_summary<-starts[success==TRUE,{bb<-max(bic);near<-bic>=bb-2;.(near_best_start_n=sum(near),near_best_start_fraction=mean(near),
  near_best_min_ari=min(ari_to_best_start[near]),near_best_median_ari=median(ari_to_best_start[near]),
  default_start_ari=ari_to_best_start[default_start][1L])},by=.(candidate_key,G,modelName)]
z<-merge(merge(cand,bs,by=c("candidate_key","G","modelName"),all.x=TRUE),start_summary,by=c("candidate_key","G","modelName"),all.x=TRUE)
z[,bootstrap_pass:=bootstrap_success_fraction>=contract$candidates$bootstrap_success_fraction & median_ari>=contract$gates$min_bootstrap_median_ari]
z[,final_pass:=prebootstrap_pass %in% TRUE & bootstrap_pass %in% TRUE]
fwrite(z,file.path(qc,"gmm_all_candidates_final_audit_v2.csv"))
best<-z[final_pass==TRUE,.SD[which.max(bic)],by=G]; fwrite(best,file.path(qc,"gmm_best_eligible_by_G_v2.csv"))
primary<-best[G %in% as.integer(unlist(contract$candidates$primary_G))]
status<-"PASS"; reason<-""
if(!nrow(primary)) {
  status<-"CANCEL_GMM_INFERENCE_RETAIN_CONTINUOUS_FPC";reason<-"No G=3 or G=4 model passed all frozen gates";chosen<-NULL
} else if(nrow(primary)==1L) {
  chosen<-primary
} else {
  d_bic<-abs(diff(primary$bic)); d_ari<-diff(range(primary$median_ari))
  if(d_bic>=contract$selection$bic_difference_indifference) chosen<-primary[which.max(bic)]
  else if(d_ari>=contract$selection$ari_difference_indifference) chosen<-primary[which.max(median_ari)]
  else chosen<-primary[G==contract$selection$prefer_G_if_indifferent][1L]
}
old<-readRDS(file.path(root,"data_derived","stage4_exposure","stage4_gmm_objects.rds"))
agreement<-NA_real_; agrees<-FALSE
if(!is.null(chosen)) {
  fits<-readRDS(file.path(out,"gmm_candidate_fits_v2.rds"))$fits; fit<-fits[[chosen$candidate_key]]
  agreement<-adjustedRandIndex(fit$classification,old$fit$classification)
  agrees<-chosen$G==old$chosen$G && chosen$modelName==old$chosen$modelName
  if(!agrees){status<-"ENHANCED_AUDIT_DISAGREES_WITH_FROZEN_STOP";reason<-"Post-outcome enhanced audit cannot replace the original outcome-blind freeze"}
}
summary<-list(status=status,reason=reason,continuous_fpc_remains_primary=TRUE,gmm_role="visualization_and_interpretation_only",
  chosen=if(is.null(chosen)) NULL else as.list(chosen[1]),agreement_with_original_modal_classification_ari=agreement,
  exact_G_and_covariance_agreement_with_original=agrees,original_freeze_unchanged=TRUE)
write_json(summary,file.path(qc,"stage5_gmm_enhanced_audit_summary.json"),pretty=TRUE,auto_unbox=TRUE,na="null")
saveRDS(summary,file.path(out,"stage5_gmm_enhanced_audit_decision.rds"))
cat("STAGE5_SELECTION_STATUS=",status,"\n",sep="")
