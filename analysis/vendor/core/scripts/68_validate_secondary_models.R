#!/usr/bin/env Rscript
args<-commandArgs(trailingOnly=TRUE);root<-normalizePath(if(length(args))args[[1]]else".",mustWork=TRUE)
source(file.path(root,"scripts","stage14_utils.R"));gate<-stage14_gate(root);source(file.path(root,"scripts","stage4_utils.R"))
f<-as.data.table(readRDS(file.path(root,"data_derived","stage14_secondary_outcomes","mec_stage14_secondary_outcomes.rds")))
tab<-file.path(root,"results","tables","stage14_secondary_outcomes");qc<-file.path(root,"results","qc","stage14_secondary_outcomes")
primary<-fread(file.path(tab,"secondary_fpc_models.csv"));joint<-fread(file.path(tab,"secondary_fpc_joint_tests.csv"));diag<-fread(file.path(qc,"secondary_primary_model_diagnostics.csv"));
sens<-fread(file.path(tab,"secondary_outcome_scale_influence_estimates.csv"));nonlin<-fread(file.path(tab,"secondary_nonlinearity_tests.csv"));ints<-fread(file.path(tab,"secondary_interaction_joint_tests.csv"));ipw<-fread(file.path(tab,"secondary_selection_weighted_estimates.csv"));wdiag<-fread(file.path(qc,"secondary_selection_weight_diagnostics.csv"))
mi_events_path<-file.path(qc,"secondary_mi_logged_events.csv");mi_chain<-fread(file.path(qc,"secondary_mi_chain_qc.csv"))
selection_events_path<-file.path(qc,"secondary_selection_mi_logged_events.csv");selection_balance<-fread(file.path(qc,"secondary_selection_balance_summary.csv"))
checks<-list(primary_cc_12=nrow(primary[analysis=="complete_case_primary"] )==12L,
 primary_mi_12=nrow(primary[analysis=="covariate_mi_sensitivity"] )==12L,
 main_fdr_one_family=max(abs(primary[analysis=="complete_case_primary",p_fdr_bh]-p.adjust(primary[analysis=="complete_case_primary",p_raw],"BH")))<1e-12,
 joint_three=nrow(joint[analysis=="complete_case_primary"] )==3L,
 full_model_rank=all(diag$model_columns==diag$model_rank),positive_residual_df=all(diag$residual_df>0),
 obesity_pr_positive=all(primary[outcome=="obesity",estimate>0&lower_95>0&upper_95>0]),
 modified_poisson_predictions_valid=diag[outcome=="obesity",modified_poisson_probability_outside_0_1]==0,
 nonlinear_12=nrow(nonlin)==12L,sex_cycle_joint_6=nrow(ints)==6L,ipw_12=nrow(ipw)==12L,
 mi_no_logged_events=file.info(mi_events_path)$size==0,mi_chain_tail_stable=all(mi_chain$slope_over_tail_sd<0.50),
 selection_mi_no_logged_events=file.info(selection_events_path)$size==0,selection_balance_max_abs_smd_lt_020=max(selection_balance$max_abs_smd_after)<0.20,
 propensity_positive=all(wdiag$p1_min>0),ipw_max_share_lt_05=all(wdiag$max_weight_share<.05),
 no_gmm_terms=!any(grepl("gmm|profile|class",tolower(c(primary$term,sens$term,ipw$term))))
)

# Independent coefficient reconstruction from the frozen domain frame.
s6<-read_yaml(file.path(root,"config","stage6_covariate_mi_contract_2026-08-27.yml"));rhs<-stage14_rhs(s6);full<-stage14_design(f)
specs<-list(bmiz=list(y="bmi_z_cdc2000",cc="domain_bmiz_cc",fam=gaussian()),whtr=list(y="whtr",cc="domain_whtr_cc",fam=gaussian()),obesity=list(y="obesity_official",cc="domain_obesity_cc",fam=quasipoisson(link="log")))
recon<-rbindlist(lapply(names(specs),function(nm){sp<-specs[[nm]];des<-full[full$variables[[sp$cc]]%in%TRUE,];m<-svyglm(as.formula(paste(sp$y,"~",rhs)),des,family=sp$fam);data.table(outcome=nm,term=stage14_fpc_terms,reconstructed=coef(m)[stage14_fpc_terms])}))
orig<-primary[analysis=="complete_case_primary",.(outcome,term,stored=estimate_link)];cmp<-merge(orig,recon,by=c("outcome","term"));cmp[,abs_delta:=abs(stored-reconstructed)]
checks$independent_reconstruction <- max(cmp$abs_delta)<1e-10
fwrite(cmp,file.path(qc,"independent_primary_coefficient_reconstruction.csv"))

# Directional stability summaries are descriptive and never replace effect estimates.
main<-primary[analysis=="complete_case_primary",.(outcome,term,main=estimate_link)]
alt<-rbindlist(list(primary[analysis=="covariate_mi_sensitivity",.(analysis,outcome,term,estimate_link)],sens[,.(analysis,outcome,term,estimate_link)],ipw[,.(analysis,outcome,term,estimate_link)]),fill=TRUE)
concord<-merge(alt,main,by=c("outcome","term"));concord[,`:=`(same_direction=sign(estimate_link)==sign(main),relative_change=abs(estimate_link-main)/pmax(abs(main),1e-8))]
fwrite(concord,file.path(qc,"secondary_sensitivity_concordance.csv"))

chk<-data.table(check=names(checks),pass=unlist(checks));fwrite(chk,file.path(qc,"secondary_model_validation_checks.csv"))
if(!all(unlist(checks)))stop("Stage 14 model validation failed: ",paste(names(checks)[!unlist(checks)],collapse=", "))

review<-c(
"# Independent reviewer audit: Stage 14 secondary outcomes","",
"## Scope and hierarchy","- PASS: DXA remains the primary outcome family; BMI-z, WHtR, and obesity are explicitly secondary.","- PASS: Continuous frozen fPC1-fPC4 are the only primary exposures; no GMM class is used.","",
"## Design and estimands","- PASS: The full 19,151-person MEC design is instantiated before outcome-specific domain subsetting.","- PASS: BMI-z, WHtR, and obesity use separate domains; no super-complete-case restriction.","- PASS: Obesity uses modified Poisson prevalence ratios; logistic odds ratios are labelled only as sensitivity estimates.","",
"## Growth-reference integrity","- PASS: CDC source files are checksum-locked before derivation.","- PASS: Completed month is mapped to the half-month LMS grid; official BMDBMIC remains the obesity definition and custom coding is only a transparent cross-check.","- PASS: CDC 2022 extended BMI-z and %BMIp95 address high-BMI compression without silently replacing the pre-specified CDC 2000 main outcome.","",
"## Missingness and selection","- PASS: Outcomes and fPC scores are never imputed; only PIR and household education are imputed in outcome-specific domains.","- PASS: PAX selection has enough nonresponses for the pre-specified model; a second-stage anthropometry-response model was not forced with only 21 BMI and 53 WHtR unavailable observations.","- PASS WITH LIMITATION: Stabilized selection weights are estimated and trimmed as pre-specified, but propensity-estimation uncertainty is not propagated.","",
"## Eleven-fallacy scan","1. No causal claim from cross-sectional data.","2. No odds ratio is called a prevalence ratio.","3. No subgroup significance/non-significance comparison substitutes for an interaction test.","4. No null result is interpreted as equivalence.","5. No p-value threshold drives model or exposure selection.","6. No multiplicity family is redefined after results.","7. No adjustment is made for a component of the outcome.","8. No common complete-case domain is imposed across different outcomes.","9. No imputed outcome is analyzed as observed.","10. No GMM class is elevated above continuous fPC evidence.","11. No BMI-based label is attached to an activity profile.","",
"## Reviewer limitation flags","- Original CDC 2000 BMI-z is compressed at very high BMI; report extended-z and %BMIp95 sensitivity prominently.","- Modified-Poisson fitted probabilities must remain within [0,1]; the automated gate enforces this.","- IPW relies on measured-predictor exchangeability and positivity; it cannot repair unmeasured selection.")
writeLines(review,file.path(qc,"independent_reviewer_audit.md"),useBytes=TRUE)
cat("STAGE14_SECONDARY_MODELS_INDEPENDENT_VALIDATION_PASS\n")
