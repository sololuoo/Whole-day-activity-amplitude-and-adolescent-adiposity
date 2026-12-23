#!/usr/bin/env Rscript
args<-commandArgs(trailingOnly=TRUE);root<-normalizePath(if(length(args))args[[1]]else".",mustWork=TRUE)
suppressPackageStartupMessages({library(data.table);library(yaml)})
tab<-file.path(root,"results","tables","stage14_secondary_outcomes");qc<-file.path(root,"results","qc","stage14_secondary_outcomes")
flow<-fread(file.path(tab,"secondary_outcome_domain_flow.csv"));est<-fread(file.path(tab,"secondary_fpc_models.csv"))[analysis=="complete_case_primary"]
jt<-fread(file.path(tab,"secondary_fpc_joint_tests.csv"))[analysis=="complete_case_primary"]
ints<-fread(file.path(tab,"secondary_interaction_joint_tests.csv"));wd<-fread(file.path(qc,"secondary_selection_weight_diagnostics.csv"));nl<-fread(file.path(tab,"secondary_nonlinearity_tests.csv"))
fmt<-function(x,d=3)formatC(x,format="f",digits=d);fmtp<-function(x)ifelse(x<.001,"<0.001",fmt(x,3))
lines<-c("# Stage 14 completion report: independent BMI-z, WHtR, and obesity domains","",
"## Analysis hierarchy","Continuous frozen fPC1-fPC4 remain the primary exposures. These three outcomes are secondary to the previously specified DXA total-fat and trunk-fat outcomes; GMM profiles were not used.","",
"## Domain flow",paste0("- ",flow$stage,": ",flow$n),"","## Main continuous-fPC models")
for(o in c("bmiz","whtr","obesity")){
 z<-est[outcome==o]; jj<-jt[outcome==o]
 lines<-c(lines,paste0("### ",o),paste0("- Joint four-fPC test: F(",jj$numerator_df,", ",fmt(jj$denominator_df,1),") = ",fmt(jj$statistic),", raw P ",fmtp(jj$p_raw),", BH-FDR P ",fmtp(jj$p_fdr_bh),"."))
 for(i in seq_len(nrow(z)))lines<-c(lines,paste0("- ",z$term[i],": ",fmt(z$estimate[i])," (95% CI ",fmt(z$lower_95[i])," to ",fmt(z$upper_95[i]),"), raw P ",fmtp(z$p_raw[i]),", FDR P ",fmtp(z$p_fdr_bh[i]),"."))
}
lines<-c(lines,"","## Pre-specified robustness checks",
paste0("- Nonlinearity: ",sum(nl$p_fdr_bh<.05)," of 12 two-df tests had BH-FDR P<0.05."),
paste0("- Sex interaction: ",sum(ints[group=="sex",p_fdr_bh]<.05)," of 3 joint tests had BH-FDR P<0.05."),
paste0("- Cycle interaction: ",sum(ints[group=="cycle",p_fdr_bh]<.05)," of 3 joint tests had BH-FDR P<0.05."),
paste0("- Selection weighting retained Kish effective sample sizes of ",paste0(wd$outcome," ",round(wd$ipw_kish),collapse="; "),"."),"",
"## Interpretation guardrails","- Cross-sectional associations only; no causal or temporal claim.","- A non-significant interaction is not evidence of identical effects.","- Modified-Poisson estimates are prevalence ratios; logistic estimates are odds-ratio sensitivities.","- Original CDC 2000 BMI-z is the main BMI outcome; extended BMI-z and %BMIp95 are high-BMI sensitivity metrics.","",
"## Decision gate","Proceed to manuscript integration only if the independent validation report is PASS and visual QA finds no clipping, unreadable 7-pt text, or inconsistent colors. Otherwise repair and rerun the affected stage.")
writeLines(lines,file.path(root,"results","stage14_secondary_outcomes_completion_report.md"),useBytes=TRUE)
cat("STAGE14_SECONDARY_REPORT_PASS\n")
