#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly=TRUE)
root <- normalizePath(if(length(args)) args[[1]] else ".",mustWork=TRUE)
source(file.path(root,"scripts","stage4_utils.R"))
options(stringsAsFactors=FALSE,warn=1,survey.lonely.psu="adjust")
suppressPackageStartupMessages({library(data.table);library(yaml);library(jsonlite);library(survey)})
gate <- system2("Rscript",c(file.path(root,"scripts","25_verify_stage6_covariate_mi_freeze.R"),root),stdout=TRUE,stderr=TRUE)
if(!any(grepl("STAGE6_COVARIATE_MI_FREEZE_GATE_PASS",gate,fixed=TRUE))) stop("Upstream freeze gate failed")
qc <- file.path(root,"results","qc","stage7_primary_models")
coef_path <- file.path(root,"results","tables","table2_primary_fpca_models.csv")
joint_path <- file.path(root,"results","tables","table2_primary_fpca_joint_tests.csv")
co <- fread(coef_path); jo <- fread(joint_path); dg <- fread(file.path(qc,"stage7_primary_model_diagnostics.csv"))
m <- read_yaml(file.path(qc,"stage7_primary_model_manifest.yml"))
checks<-list(); add<-function(n,p,o,e)checks[[length(checks)+1L]]<<-data.table(check=n,pass=isTRUE(p),observed=as.character(o),expected=as.character(e))
add("two_analysis_types",uniqueN(co$analysis)==2L,uniqueN(co$analysis),2L)
add("eight_coefficients_each",all(co[, .N,by=analysis]$N==8L),paste(co[,.N,by=analysis]$N,collapse=","),"8,8")
add("two_joint_tests_each",all(jo[, .N,by=analysis]$N==2L),paste(jo[,.N,by=analysis]$N,collapse=","),"2,2")
add("continuous_fpc_terms_only",setequal(unique(co$term),paste0("fpc_svy_z",1:4)),paste(unique(co$term),collapse=","),"fpc_svy_z1-4")
add("no_gmm_model",isFALSE(m$gmm_models_fitted),m$gmm_models_fitted,FALSE)
add("all_estimates_finite",all(is.finite(co$estimate)&is.finite(co$se)&co$se>0),sum(is.finite(co$estimate)&is.finite(co$se)&co$se>0),nrow(co))
add("all_CI_ordered",all(co$lower_95<co$estimate&co$estimate<co$upper_95),sum(co$lower_95<co$estimate&co$estimate<co$upper_95),nrow(co))
add("positive_residual_df",all(co$residual_df>0)&all(jo$denominator_df>0),paste(range(co$residual_df),range(jo$denominator_df),collapse=","),">0")
add("model_matrix_full_rank",all(dg$model_columns==dg$model_rank),paste(dg$model_rank,dg$model_columns,sep="/",collapse=","),"equal")
add("scaled_condition_number_acceptable",all(dg$weighted_scaled_design_condition_number<100),max(dg$weighted_scaled_design_condition_number),"<100")
add("fpc_weighted_VIF_acceptable",all(dg$max_fpc_weighted_vif<5),max(dg$max_fpc_weighted_vif),"<5")
bh_ok <- co[,all(abs(p_fdr_bh-p.adjust(p_raw,"BH"))<1e-12),by=analysis][,all(V1)]
holm_ok <- jo[,all(abs(p_holm-p.adjust(p_raw,"holm"))<1e-12),by=analysis][,all(V1)]
add("BH_recomputed",bh_ok,bh_ok,TRUE); add("Holm_recomputed",holm_ok,holm_ok,TRUE)
paths<-c(cc_models=file.path(root,"data_derived","stage7_primary_models","primary_complete_case_models.rds"),mi_pooled=file.path(root,"data_derived","stage7_primary_models","primary_mi_pooled_results.rds"),coefficients=coef_path,joint_tests=joint_path,diagnostics=file.path(qc,"stage7_primary_model_diagnostics.csv"))
obs<-vapply(paths,sha256_file,character(1)); exp<-unlist(m$output_sha256,use.names=TRUE)[names(paths)]
add("model_output_hashes",identical(unname(obs),unname(exp)),sum(obs==exp),length(paths))
mods<-readRDS(paths[["cc_models"]])
rt<-rbindlist(lapply(names(mods),function(nm){x<-regTermTest(mods[[nm]],~fpc_svy_z1+fpc_svy_z2+fpc_svy_z3+fpc_svy_z4,method="Wald");data.table(outcome=nm,F=as.numeric(x$Ftest),p=as.numeric(x$p),ndf=x$df,ddf=x$ddf)}))
jcc<-jo[analysis=="complete_case_primary"][match(rt$outcome,outcome)]
add("regTermTest_independent_crosscheck",all(abs(rt$F-jcc$statistic)<1e-10&abs(rt$p-jcc$p_raw)<1e-12&rt$ndf==jcc$numerator_df&rt$ddf==jcc$denominator_df),max(abs(rt$p-jcc$p_raw)),"exact within tolerance")
tab<-rbindlist(checks);fwrite(tab,file.path(qc,"stage7_independent_validation.csv"))

wide<-dcast(co, outcome+term~analysis,value.var="estimate")
wide[,direction_concordant:=sign(complete_case_primary)==sign(multiple_imputation_sensitivity)]
wide[,absolute_difference:=abs(complete_case_primary-multiple_imputation_sensitivity)]
fwrite(wide,file.path(qc,"stage7_cc_vs_mi_concordance.csv"))
verdict<-if(all(tab$pass))"PASS_WITH_REQUIRED_SELECTION_SENSITIVITY" else "FAIL"
report<-c("# Independent reviewer audit: continuous fPC complex-survey primary models","",paste0("Verdict: **",verdict,"**"),"",
  sprintf("Mechanical checks passed: %d/%d.",sum(tab$pass),nrow(tab)),"",
  "## Methodology assessment","",
  "- The analysis preserves the full MEC design before outcome-specific domain subsetting and uses four-year MEC weights, strata, and PSU identifiers.",
  "- The frozen continuous fPC1-fPC4 are the only rhythm exposures in the primary model; GMM has not been fitted against DXA in this stage.",
  "- Effects are percentage-point differences in DXA fat percentage per 1 survey-weighted SD of fPC score. All eight component estimates and both joint tests are retained regardless of p-value.",
  "- Complete-case inference uses design-based Wald F tests. MI is explicitly secondary and uses Rubin pooling with Barnard-Rubin small-sample degrees-of-freedom adjustment; its joint four-parameter test is an approximate multivariate Rubin/D1 Wald F sensitivity test.",
  "- The 32 design degrees of freedom exceed the fitted parameter degrees of freedom, but residual design degrees of freedom are limited; confidence intervals and p-values must be interpreted with this reduced precision.",
  "- Robust survey standard errors address the sampling design, but do not make the cross-sectional association causal or remove unmeasured confounding.","",
  "## Fallacy scan","",
  "- Reverse causation: present as an unavoidable interpretation risk; causal wording is prohibited.",
  "- Survivorship/selection bias: DXA/PAX selection imbalance was detected in Stage 5; inverse-probability selection weighting remains required before final interpretation.",
  "- P-hacking/selective reporting: mitigated by exposure, covariate, model, and multiplicity freezes and by retaining all fPC/outcome results.",
  "- Multicollinearity/overfitting: model matrices are full rank and diagnostics are exported; low residual design df remains a precision concern.",
  "- Simpson's paradox/sex heterogeneity: not resolved by this overall model; the prespecified joint fPC-by-sex stage remains necessary.",
  "- Ecological fallacy: not detected; unit of analysis and inference is the individual adolescent under population weighting.",
  "- Multiple testing: Holm controls the two joint primary tests and BH-FDR controls eight component tests; unadjusted 95% CIs are labeled as such.","",
  "## Required before manuscript-level conclusions","",
  "1. Run the prespecified PAX/DXA inverse-probability selection-weighting sensitivity analysis.",
  "2. Run sex-interaction joint tests and report sex-specific slopes without comparing significance labels.",
  "3. Complete the prespecified outcome-scale, nonlinearity, influence-point, age-definition, and cycle-consistency sensitivities.")
writeLines(report,file.path(qc,"stage7_independent_methodology_review.md"),useBytes=TRUE)
write_json(list(status=verdict,checks_passed=sum(tab$pass),checks_total=nrow(tab),cc_mi_direction_concordant=sum(wide$direction_concordant),cc_mi_comparisons=nrow(wide),max_cc_mi_absolute_difference=max(wide$absolute_difference)),file.path(qc,"stage7_validation_summary.json"),pretty=TRUE,auto_unbox=TRUE)
if(!all(tab$pass))stop("Stage 7 validation failed: ",paste(tab[pass==FALSE,check],collapse=", "))
cat("STAGE7_INDEPENDENT_VALIDATION_PASS\n")
