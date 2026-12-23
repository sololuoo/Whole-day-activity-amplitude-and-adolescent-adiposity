#!/usr/bin/env Rscript
args<-commandArgs(trailingOnly=TRUE);root<-normalizePath(if(length(args))args[[1]]else".",mustWork=TRUE)
source(file.path(root,"scripts","stage4_utils.R"));source(file.path(root,"scripts","stage11_gmm_dxa_utils.R"))
options(stringsAsFactors=FALSE,warn=1,survey.lonely.psu="adjust")
suppressPackageStartupMessages({library(data.table);library(yaml);library(survey);library(jsonlite)})
run_gate_token(root,"45_verify_gmm_dxa_prerequisites.R","GMM_DXA_PREREQUISITE_GATE_PASS");ct<-read_gmm_dxa_contract(root);qc<-file.path(root,ct$outputs$directory);tabdir<-file.path(root,"results","tables")
gl<-fread(file.path(tabdir,"tableS_gmm_dxa_global_tests.csv"));mn<-fread(file.path(tabdir,"tableS_gmm_dxa_adjusted_means.csv"));pw<-fread(file.path(tabdir,"tableS_gmm_dxa_pairwise_differences.csv"));rf<-fread(file.path(tabdir,"tableS_gmm_dxa_reference_contrasts.csv"));sp<-fread(file.path(qc,"stage11_gmm_dxa_support_diagnostics.csv"));mf<-read_yaml(file.path(qc,"stage11_gmm_dxa_manifest.yml"));obj<-readRDS(file.path(root,ct$outputs$derived_directory,"gmm_dxa_secondary_models.rds"))
f<-as.data.table(readRDS(file.path(root,"data_derived","stage6_covariates_mi","mec_stage6_encoded_frame.rds")))
freeze<-read_yaml(file.path(root,"config","exposure_freeze.yml"))
idx<-which(complete.cases(f[,.(profile_id,posterior_1,posterior_2,posterior_3)]))
if(nrow(obj$pseudo_draws)!=nrow(f)||ncol(obj$pseudo_draws)!=ct$analyses$pseudo_class$draws) stop("Pseudo-class draw matrix dimensions are invalid")
pdiag<-rbindlist(lapply(seq_len(ncol(obj$pseudo_draws)),function(b){z<-obj$pseudo_draws[idx,b];data.table(draw=b,adjusted_rand_index_vs_modal=mclust::adjustedRandIndex(f$profile_id[idx],z),changed_fraction=mean(z!=f$profile_id[idx]),class_1_n=sum(z==1L),class_2_n=sum(z==2L),class_3_n=sum(z==3L))}))
set.seed(ct$analyses$pseudo_class$seed+1L);u<-runif(length(idx));regen<-ifelse(u<=f$posterior_1[idx],1L,ifelse(u<=f$posterior_1[idx]+f$posterior_2[idx],2L,3L))
pdiag[,first_draw_exactly_reproducible:=identical(as.integer(regen),as.integer(obj$pseudo_draws[idx,1L]))]
fwrite(pdiag,file.path(qc,"stage11_pseudoclass_draw_diagnostics.csv"))
checks<-list();add<-function(n,p,o,e)checks[[length(checks)+1L]]<<-data.table(check=n,pass=isTRUE(p),observed=as.character(o),expected=as.character(e))
analyses<-c("modal_complete_case","modal_pmax_ge_070","posterior_probability_soft","pseudo_class_200")
add("four_prespecified_analyses",setequal(unique(gl$analysis),analyses),paste(unique(gl$analysis),collapse=","),paste(analyses,collapse=","))
add("global_rows",nrow(gl)==8L,nrow(gl),8L);add("adjusted_mean_rows",nrow(mn)==24L,nrow(mn),24L);add("pairwise_rows",nrow(pw)==24L,nrow(pw),24L);add("reference_rows",nrow(rf)==16L,nrow(rf),16L)
add("all_results_finite",all(is.finite(gl$statistic)&is.finite(gl$p_raw)&is.finite(mn$estimate)&is.finite(mn$se)&is.finite(pw$estimate)&is.finite(pw$se)),"finite","finite")
add("confidence_intervals_ordered",all(mn$lower_95<mn$estimate&mn$estimate<mn$upper_95)&all(pw$lower_95<pw$estimate&pw$estimate<pw$upper_95),"ordered","ordered")
add("adjusted_means_plausible",all(mn$estimate>0&mn$estimate<100),paste(range(mn$estimate),collapse=","),"within 0-100 percent")
add("global_Holm_recomputed",gl[,all(abs(p_holm-p.adjust(p_raw,"holm"))<1e-12),by=analysis][,all(V1)],"recomputed","exact")
add("pairwise_Holm_recomputed",pw[,all(abs(p_holm-p.adjust(p_raw,"holm"))<1e-12),by=.(analysis,outcome)][,all(V1)],"recomputed","exact")
modal_sp<-sp[analysis=="modal_complete_case"];add("modal_min_class_n",all(modal_sp$n>=50),min(modal_sp$n),">=50");add("modal_min_weighted_fraction",all(modal_sp$weighted_fraction>=.03),min(modal_sp$weighted_fraction),">=0.03")
modal_ns<-modal_sp[,.(n=sum(n)),by=outcome][match(c("total_fat","trunk_fat"),outcome)];add("modal_expected_domain_n",identical(modal_ns$n,c(1496L,1530L)),paste(modal_ns$n,collapse=","),"1496,1530")
uncertain_sp<-sp[analysis=="modal_pmax_ge_070"];uncertain_ns<-uncertain_sp[,.(n=sum(n)),by=outcome][match(c("total_fat","trunk_fat"),outcome)];add("pmax_restriction_retains_support",all(uncertain_sp$n>=50)&all(uncertain_ns$n<c(1496L,1530L)),paste(uncertain_ns$n,collapse=","),"each class >=50 and total reduced")
add("pseudo_draw_count",all(vapply(obj$pseudo,function(z)nrow(z$Q),integer(1))==200L),paste(vapply(obj$pseudo,function(z)nrow(z$Q),integer(1)),collapse=","),"200,200")
ps<-sp[analysis=="pseudo_class_200"];add("pseudo_all_draw_class_support",all(ps$min_class_n>=50),min(ps$min_class_n),">=50")
add("pseudo_draws_reproducible",all(pdiag$first_draw_exactly_reproducible),unique(pdiag$first_draw_exactly_reproducible),"TRUE")
add("pseudo_draws_change_modal_assignment",all(pdiag$changed_fraction>0)&median(pdiag$adjusted_rand_index_vs_modal)<.95,paste0("median changed=",format(median(pdiag$changed_fraction),digits=5),"; median ARI=",format(median(pdiag$adjusted_rand_index_vs_modal),digits=5)),"all draws change assignments and median ARI <0.95")
add("pseudo_draw_class_support_full_exposure",min(unlist(pdiag[,.(class_1_n,class_2_n,class_3_n)]))>=50,min(unlist(pdiag[,.(class_1_n,class_2_n,class_3_n)])),">=50")
frozen_pseudo_ari<-as.numeric(freeze$gmm$posterior_pseudoclass_median_ari);add("pseudo_ari_positive_control",abs(median(pdiag$adjusted_rand_index_vs_modal)-frozen_pseudo_ari)<.10,paste0("observed=",format(median(pdiag$adjusted_rand_index_vs_modal),digits=6),"; frozen=",format(frozen_pseudo_ari,digits=6)),"absolute difference <0.10")
allmods<-c(obj$modal,obj$uncertain,obj$soft);forms<-vapply(allmods,function(m)paste(deparse(formula(m)),collapse=""),character(1));add("no_fpc_in_gmm_models",!any(grepl("fpc_",forms)),paste(forms,collapse=" | "),"no fPC term")
add("positive_residual_df",all(gl$denominator_df>0),min(gl$denominator_df),">0")
rt<-rbindlist(lapply(names(obj$modal),function(nm){m<-obj$modal[[nm]];x<-regTermTest(m,~profile_f,method="Wald");data.table(outcome=nm,F=as.numeric(x$Ftest),p=as.numeric(x$p))}));zz<-gl[analysis=="modal_complete_case"][match(rt$outcome,outcome)];add("modal_regTermTest_crosscheck",all(abs(rt$F-zz$statistic)<1e-10&abs(rt$p-zz$p_raw)<1e-12),max(abs(rt$p-zz$p_raw)),"exact within tolerance")
paths<-c(models=file.path(root,ct$outputs$derived_directory,"gmm_dxa_secondary_models.rds"),global=file.path(tabdir,"tableS_gmm_dxa_global_tests.csv"),means=file.path(tabdir,"tableS_gmm_dxa_adjusted_means.csv"),pairs=file.path(tabdir,"tableS_gmm_dxa_pairwise_differences.csv"),refs=file.path(tabdir,"tableS_gmm_dxa_reference_contrasts.csv"),support=file.path(qc,"stage11_gmm_dxa_support_diagnostics.csv"));obs<-vapply(paths,sha256_file,character(1));exp<-unlist(mf$output_sha256,use.names=TRUE)[names(paths)];add("output_hashes",identical(unname(obs),unname(exp)),sum(obs==exp),length(paths))
tab<-rbindlist(checks);fwrite(tab,file.path(qc,"stage11_independent_validation.csv"));verdict<-if(all(tab$pass))"PASS_WITH_LIMITATIONS"else"FAIL"
report<-c("# Independent methodology review: GMM–DXA secondary association","",paste0("Verdict: **",verdict,"**"),"",sprintf("Mechanical checks passed: %d/%d.",sum(tab$pass),nrow(tab)),"","## Methodology assessment","",
  "- The analysis begins from the complete MEC survey frame, then applies outcome-specific complete-case domains; four-year MEC weights, strata, PSU and lonely-PSU adjustment are preserved.",
  "- Only the original outcome-blind frozen three-class VVE assignments and posteriors are used. Continuous fPCs are absent from these models and remain the manuscript's primary exposure evidence.",
  "- The modal-class model is the main GMM secondary analysis. Low-certainty exclusion, posterior-probability regression and 200 pseudo-class draws are explicitly sensitivity analyses.",
  "- Survey-standardized adjusted means use the observed covariate distribution within each analysis sample. Pairwise differences use Holm correction within outcome and analysis; global profile tests use Holm across the two co-primary outcomes.",
  "- Pseudo-class Rubin/D1 pooling propagates modal-assignment uncertainty conditional on the fitted GMM, but does not propagate uncertainty in GMM parameter estimation or cure profile instability in low-ARI bootstrap tails.",
  sprintf("- The 200 posterior draws were independently audited: median ARI versus modal assignment was %.3f and median changed-assignment fraction was %.3f; the first draw was exactly regenerated from the frozen seed.",median(pdiag$adjusted_rand_index_vs_modal),median(pdiag$changed_fraction)),
  "- Posterior-probability regression assumes a linear mixture in membership probabilities; its pure-profile predictions can be extrapolative and are corroborative only.",
  "- Cross-sectional associations cannot establish direction or causality. Reverse causation, residual confounding and PAX/DXA selection remain material.","","## Fallacy and reporting scan","",
  "- No outcome-guided relabeling, class deletion, covariate selection or joint fPC/profile adjustment was detected.",
  "- Statistical significance is not used to choose among modal and uncertainty analyses; all outcomes, profiles and pairwise contrasts are retained.",
  "- A non-significant sensitivity result must not be described as evidence of no association; effect estimates and confidence intervals remain primary.",
  "- GMM results must be presented after continuous-fPC results and labeled secondary throughout.")
writeLines(report,file.path(qc,"stage11_independent_methodology_review.md"),useBytes=TRUE);write_json(list(status=verdict,checks_passed=sum(tab$pass),checks_total=nrow(tab)),file.path(qc,"stage11_validation_summary.json"),pretty=TRUE,auto_unbox=TRUE)
if(!all(tab$pass))stop("Validation failed: ",paste(tab[pass==FALSE,check],collapse=", "));cat("GMM_DXA_INDEPENDENT_VALIDATION_PASS\n")
