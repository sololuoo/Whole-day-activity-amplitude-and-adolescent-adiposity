#!/usr/bin/env Rscript
args<-commandArgs(trailingOnly=TRUE);root<-normalizePath(if(length(args))args[[1]]else".",mustWork=TRUE)
source(file.path(root,"scripts","stage4_utils.R"));options(stringsAsFactors=FALSE,warn=1)
suppressPackageStartupMessages({library(data.table);library(yaml);library(jsonlite)})
qc<-file.path(root,"results","qc","stage8_selection_weights");out<-file.path(root,"data_derived","stage8_selection_weights")
m<-read_yaml(file.path(qc,"stage8_selection_weight_manifest.yml"));ct<-file.path(root,"config","stage8_selection_weight_contract_2026-08-27.yml")
checks<-list();add<-function(n,p,o,e)checks[[length(checks)+1L]]<<-data.table(check=n,pass=isTRUE(p),observed=as.character(o),expected=as.character(e))
add("pre_model_manifest",identical(m$status,"PASS_PENDING_INDEPENDENT_VALIDATION")&&identical(m$weighted_outcome_models_fitted,FALSE),paste(m$status,m$weighted_outcome_models_fitted),"pre-model")
add("contract_hash",identical(sha256_file(ct),m$contract_sha256),sha256_file(ct),m$contract_sha256)
paths<-c(mi=file.path(out,"selection_predictor_mi.rds"),weights=file.path(out,"selection_weights.rds"));obs<-vapply(paths,sha256_file,character(1));exp<-unlist(m$output_sha256,use.names=TRUE)[names(paths)]
add("derived_hashes",identical(unname(obs),unname(exp)),sum(obs==exp),length(paths))
w<-as.data.table(readRDS(paths[["weights"]]));dg<-fread(file.path(qc,"stage8_selection_weight_diagnostics.csv"));bal<-fread(file.path(qc,"stage8_balance_summary.csv"));fb<-fread(file.path(qc,"stage8_fpc_balance.csv"))
add("outcome_specific_counts",w[outcome=="total_fat",.N]==1630L&&w[outcome=="trunk_fat",.N]==1668L,paste(w[,.N,by=outcome]$N,collapse=","),"1630,1668")
add("probabilities_strictly_bounded",all(w$p_stage1>0&w$p_stage1<1&w$p_stage2>0&w$p_stage2<1),paste(range(c(w$p_stage1,w$p_stage2)),collapse=":"),"(0,1)")
add("weights_positive_finite",all(is.finite(w$combined_weight)&w$combined_weight>0),sum(is.finite(w$combined_weight)&w$combined_weight>0),nrow(w))
add("truncation_exact",all(abs(dg$fraction_lower_trimmed-.01)<.002&abs(dg$fraction_upper_trimmed-.01)<.002),paste(dg$fraction_lower_trimmed,dg$fraction_upper_trimmed,collapse=","),"approximately 0.01 each tail")
add("effective_sample_retained",all(dg$adjusted_kish/dg$base_kish>.50),min(dg$adjusted_kish/dg$base_kish),">0.50")
add("no_extreme_probability_among_selected",all(dg$p1_min>.01&dg$p2_min>.01),min(c(dg$p1_min,dg$p2_min)),">0.01")
before<-bal[,max(abs(max_abs_smd_before))];after<-bal[,max(abs(max_abs_smd_after))]
add("baseline_balance_improved",after<before,paste(before,"->",after),"after < before")
add("fpc_balance_improved",max(abs(fb$smd_after))<max(abs(fb$smd_before)),paste(max(abs(fb$smd_before)),"->",max(abs(fb$smd_after))),"after < before")
events_path<-file.path(qc,"stage8_mice_logged_events.csv");events<-if(file.exists(events_path)&&file.info(events_path)$size>0)fread(events_path)else data.table()
add("no_unresolved_MICE_events",nrow(events)==0L,nrow(events),0L)
tab<-rbindlist(checks);fwrite(tab,file.path(qc,"stage8_selection_weight_independent_validation.csv"))
verdict<-if(all(tab$pass))"PASS" else "FAIL"
report<-c("# Independent methodology review: stabilized inverse-probability selection weights","",paste0("Verdict: **",verdict,"**"),"",sprintf("Checks passed: %d/%d.",sum(tab$pass),nrow(tab)),"",
 "## Reviewer assessment","","- Sequential factorization is scientifically preferable to a one-stage model because fPCs are undefined before valid PAX trajectories. Stage 1 targets PAX-trajectory availability; Stage 2 targets outcome availability conditional on PAX and includes frozen fPC1-fPC4.",
 "- Both propensity stages use survey-weighted quasibinomial models. Missing baseline predictors are handled by 40-fold MI, and propensity predictions are averaged before weights are frozen.",
 "- Stabilized factors are truncated at prespecified 1st/99th percentiles before multiplication by WTMEC4YR. Positivity, tail truncation, effective sample size, and covariate/fPC balance are explicitly audited.",
 "- These weights address measured selection only. They cannot recover selection on unobserved pregnancy or DXA exclusion causes, and treating estimated weights as fixed may understate uncertainty; results remain sensitivity analyses.","",
 "## Gate for outcome modeling","",paste0("- Maximum baseline absolute SMD: ",format(before,digits=3)," before and ",format(after,digits=3)," after weighting."),paste0("- Maximum fPC absolute SMD: ",format(max(abs(fb$smd_before)),digits=3)," before and ",format(max(abs(fb$smd_after)),digits=3)," after weighting."),paste0("- Minimum adjusted/base Kish ESS ratio: ",format(min(dg$adjusted_kish/dg$base_kish),digits=3),"."))
writeLines(report,file.path(qc,"stage8_selection_weight_methodology_review.md"),useBytes=TRUE)
write_json(list(status=verdict,checks_passed=sum(tab$pass),checks_total=nrow(tab),max_baseline_smd_before=before,max_baseline_smd_after=after,max_fpc_smd_before=max(abs(fb$smd_before)),max_fpc_smd_after=max(abs(fb$smd_after)),min_ess_ratio=min(dg$adjusted_kish/dg$base_kish)),file.path(qc,"stage8_selection_weight_validation_summary.json"),pretty=TRUE,auto_unbox=TRUE)
if(!all(tab$pass))stop("Stage 8 selection-weight validation failed: ",paste(tab[pass==FALSE,check],collapse=", "))
m$status<-"PASS";m$independent_validation_sha256<-sha256_file(file.path(qc,"stage8_selection_weight_independent_validation.csv"));write_yaml(m,file.path(qc,"stage8_selection_weight_manifest.yml"))
cat("STAGE8_SELECTION_WEIGHT_VALIDATION_PASS\n")
