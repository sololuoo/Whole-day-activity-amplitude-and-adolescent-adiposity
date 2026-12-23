#!/usr/bin/env Rscript
args<-commandArgs(trailingOnly=TRUE);root<-normalizePath(args[[1]],mustWork=TRUE);run_id<-args[[2]]
suppressPackageStartupMessages({library(data.table);library(yaml);library(jsonlite);library(survey)})
source(file.path(root,"scripts","stage4_utils.R"));options(stringsAsFactors=FALSE,warn=1,survey.lonely.psu="adjust")
gate<-function(script,token){z<-system2("Rscript",c(file.path(root,"scripts",script),root),stdout=TRUE,stderr=TRUE);if(!is.null(attr(z,"status"))||!any(grepl(token,z,fixed=TRUE)))stop("Upstream gate failed: ",script)}
gate("19_verify_exposure_freeze.R","EXPOSURE_FREEZE_GATE_PASS");gate("23_verify_stage5_domain_freeze.R","STAGE5_DOMAIN_FREEZE_GATE_PASS");gate("25_verify_stage6_covariate_mi_freeze.R","STAGE6_COVARIATE_MI_FREEZE_GATE_PASS")
ct<-read_yaml(file.path(root,"config","stage12_accelerometer_sensitivity_contract.yml"));dd<-file.path(root,ct$outputs$derived_directory,run_id);qc<-file.path(root,ct$outputs$qc_directory,run_id);td<-file.path(root,"results","tables")
cm<-fromJSON(file.path(dd,"curve_build_manifest.json"));mm<-read_yaml(file.path(qc,"stage12_accelerometer_sensitivity_manifest.yml"));flow<-fread(file.path(dd,"accelerometer_sensitivity_cohort_flow.csv"));cf<-fread(file.path(td,"sensitivity_accelerometer_fpca_models.csv"));jt<-fread(file.path(td,"sensitivity_accelerometer_fpca_joint_tests.csv"));st<-fread(file.path(qc,"accelerometer_fpca_stability.csv"));sc<-fread(file.path(qc,"accelerometer_score_concordance.csv"));dm<-fread(file.path(qc,"accelerometer_domain_counts.csv"));dg<-fread(file.path(qc,"accelerometer_model_diagnostics.csv"));mods<-readRDS(file.path(dd,"accelerometer_sensitivity_models.rds"))
checks<-list();add<-function(n,p,o,e)checks[[length(checks)+1L]]<<-data.table(check=n,pass=isTRUE(p),observed=as.character(o),expected=as.character(e))
sn<-names(ct$scenarios);sens<-setdiff(sn,"primary_reproduction")
add("seven_scenarios_including_positive_control",setequal(flow$scenario,sn)&nrow(flow)==7L,paste(flow$scenario,collapse=","),paste(sn,collapse=","))
add("coefficient_rows_complete",nrow(cf)==length(sn)*2L*4L,nrow(cf),56L);add("joint_rows_complete",nrow(jt)==length(sn)*2L,nrow(jt),14L);add("stability_rows_complete",nrow(st)==length(sn)*4L,nrow(st),28L);add("domain_rows_complete",nrow(dm)==length(sn)*2L,nrow(dm),14L)
add("primary_curves_exactly_reproduced",cm$primary_reproduction_max_abs_error<=as.numeric(ct$validation_gates$primary_curve_max_absolute_error),cm$primary_reproduction_max_abs_error,paste0("<=",ct$validation_gates$primary_curve_max_absolute_error))
add("primary_scores_exactly_reproduced",max(sc[scenario=="primary_reproduction"]$max_absolute_difference)<=as.numeric(ct$validation_gates$primary_score_max_absolute_error),max(sc[scenario=="primary_reproduction"]$max_absolute_difference),paste0("<=",ct$validation_gates$primary_score_max_absolute_error))
add("primary_models_exactly_reproduced",max(cf[scenario=="primary_reproduction"]$absolute_difference_from_primary)<=as.numeric(ct$validation_gates$primary_model_max_absolute_coefficient_error),max(cf[scenario=="primary_reproduction"]$absolute_difference_from_primary),paste0("<=",ct$validation_gates$primary_model_max_absolute_coefficient_error))
pN<-flow[scenario=="primary_reproduction"]$participants_curve_eligible
add("cohort_monotonic_relaxations",flow[scenario=="valid_day_18h"]$participants_curve_eligible>=pN&&flow[scenario=="minimum_days_3"]$participants_curve_eligible>=pN&&flow[scenario=="completeness_90"]$participants_curve_eligible>=pN,paste(flow[scenario%in%c("valid_day_18h","minimum_days_3","completeness_90")]$participants_curve_eligible,collapse=","),paste0(">=",pN))
add("cohort_monotonic_restrictions",flow[scenario=="minimum_days_5"]$participants_curve_eligible<=pN&&flow[scenario=="complete_no_interpolation"]$participants_curve_eligible<=pN&&flow[scenario=="exclude_transition"]$participants_curve_eligible<=pN,paste(flow[scenario%in%c("minimum_days_5","complete_no_interpolation","exclude_transition")]$participants_curve_eligible,collapse=","),paste0("<=",pN))
add("complete_curve_has_no_missing_bins",flow[scenario=="complete_no_interpolation"]$maximum_missing_bins==0,flow[scenario=="complete_no_interpolation"]$maximum_missing_bins,0)
add("ninety_percent_rule_respected",flow[scenario=="completeness_90"]$maximum_missing_bins<=28,flow[scenario=="completeness_90"]$maximum_missing_bins,"<=28")
add("all_model_numbers_finite",all(is.finite(cf$estimate)&is.finite(cf$se)&is.finite(cf$lower_95)&is.finite(cf$upper_95)&is.finite(jt$statistic)&is.finite(jt$p_raw)),"finite","finite")
add("confidence_intervals_ordered",all(cf$lower_95<cf$estimate&cf$estimate<cf$upper_95),"ordered","ordered")
add("positive_design_residual_df",all(dg$design_df>0&dg$residual_df>0),paste(min(dg$design_df),min(dg$residual_df),sep=","),">0")
add("full_rank_models",all(dg$model_columns==dg$model_rank),sum(dg$model_columns==dg$model_rank),nrow(dg))
add("adequate_outcome_support",all(dm$n_complete_case>=1000),min(dm$n_complete_case),">=1000")
add("joint_Holm_exact",jt[,all(abs(p_holm-p.adjust(p_raw,"holm"))<1e-12),by=scenario][,all(V1)],"recomputed","exact")
add("component_FDR_exact",cf[,all(abs(p_fdr-p.adjust(p_raw,"BH"))<1e-12),by=scenario][,all(V1)],"recomputed","exact")
add("refitted_fpca_diagnostics_finite",all(is.finite(st$loading_correlation)&is.finite(st$score_correlation_projection_vs_refit)&is.finite(st$variance_explained_refit)&is.finite(st$max_subspace_angle_deg)),"finite","finite")
forms<-unlist(lapply(mods,function(z)vapply(z,function(m)paste(deparse(formula(m)),collapse=""),character(1))));add("no_gmm_or_outcome_defined_exposure",!any(grepl("profile|posterior|BMI|waist|sleep|MVPA",forms,ignore.case=TRUE)),paste(forms,collapse=" | "),"none of forbidden terms")
paths<-c(models=file.path(dd,"accelerometer_sensitivity_models.rds"),scores=file.path(dd,"accelerometer_sensitivity_projected_scores.rds"),coefs=file.path(td,"sensitivity_accelerometer_fpca_models.csv"),joint=file.path(td,"sensitivity_accelerometer_fpca_joint_tests.csv"),stability=file.path(qc,"accelerometer_fpca_stability.csv"),score_concordance=file.path(qc,"accelerometer_score_concordance.csv"),domains=file.path(qc,"accelerometer_domain_counts.csv"),diagnostics=file.path(qc,"accelerometer_model_diagnostics.csv"));obs<-vapply(paths,sha256_file,character(1));exp<-unlist(mm$output_sha256,use.names=TRUE)[names(paths)];add("model_output_hashes_exact",identical(unname(obs),unname(exp)),sum(obs==exp),length(paths))
tab<-rbindlist(checks);fwrite(tab,file.path(qc,"stage12_independent_validation.csv"));verdict<-if(all(tab$pass))"PASS_WITH_LIMITATIONS"else"FAIL"
minload<-st[scenario%in%sens,min(loading_correlation)];minscore<-st[scenario%in%sens,min(score_correlation_projection_vs_refit)];dirn<-cf[scenario%in%sens,sum(direction_concordant)];dirt<-cf[scenario%in%sens,.N]
review<-c("# Independent methodology review: accelerometer-definition sensitivity package","",paste0("Verdict: **",verdict,"**"),"",sprintf("Mechanical checks passed: %d/%d.",sum(tab$pass),nrow(tab)),"","## Design assessment","",
  "- Six alternatives change one accelerometer rule at a time. The 5-minute bin rule, two-day contribution rule, raw-MIMS transform, 9-basis Fourier smoother, four retained components, covariates and NHANES design remain fixed.",
  "- Association scores are projections onto the outcome-blind frozen primary mean and oriented loadings, standardized on the frozen primary scale. This preserves the estimand across altered monitoring definitions.",
  "- Separate refitted fPCAs are used only to diagnose construct stability and are never selected using DXA results.",
  "- The full MEC survey design is created before outcome-specific alternative-domain subsetting. GMMs, BMI and trajectory-derived coarse activity measures are absent from all models.",
  sprintf("- Across alternative definitions, the minimum matched loading correlation was %.3f and the minimum projection-versus-refit score correlation was %.3f; these are stability diagnostics, not model-selection criteria.",minload,minscore),
  sprintf("- Direction agreed with the frozen primary coefficient in %d/%d component–outcome estimates. Discordance, if present, must be reported rather than used to drop a scenario.",dirn,dirt),
  "- Primary reconstruction is a deterministic positive control and is not counted as an additional sensitivity analysis.","","## Eleven-item statistical fallacy scan","",
  "1. P-value dichotomization: prohibited; effect estimates and confidence intervals lead interpretation.",
  "2. Non-significance as absence: prohibited; imprecision is distinguished from evidence of no association.",
  "3. Difference in significance: prohibited; scenarios are compared by estimates and intervals, not significant/non-significant labels.",
  "4. Multiplicity: joint tests use Holm across outcomes and component tests use BH-FDR within scenario; sensitivity results remain corroborative.",
  "5. Causal overreach: prohibited because NHANES is cross-sectional.",
  "6. Overadjustment: BMI, waist, sleep and total activity are excluded from the primary covariate set.",
  "7. Selection/collider bias: alternative monitoring eligibility changes the analysis population; this cannot be interpreted as an intervention effect.",
  "8. Model assumptions: Gaussian percentage-point models retain survey-robust variance but cannot remove functional-form or residual-confounding concerns.",
  "9. Measurement/construct drift: frozen projection is primary; refitted fPCA correlations quantify, but do not eliminate, drift.",
  "10. Researcher degrees of freedom/double dipping: all six scenarios were frozen before these DXA models and all are retained.",
  "11. Generalizability: estimates pertain to the represented U.S. adolescent populations satisfying each monitoring definition; PAX nonresponse remains material.","","## Limitations","",
  "- Alternative-score uncertainty from estimating the original fPCA basis is not propagated into survey regression standard errors.",
  "- One-factor-at-a-time analyses do not estimate interactions among monitoring rules.",
  "- Sensitivity cohorts target slightly different observed populations; changes can reflect both measurement robustness and population composition.")
writeLines(review,file.path(qc,"stage12_independent_methodology_review.md"),useBytes=TRUE);write_json(list(status=verdict,checks_passed=sum(tab$pass),checks_total=nrow(tab),minimum_loading_correlation=minload,minimum_projection_refit_score_correlation=minscore,direction_concordant=dirn,direction_comparisons=dirt),file.path(qc,"stage12_validation_summary.json"),pretty=TRUE,auto_unbox=TRUE)
if(!all(tab$pass))stop("Stage 12 validation failed: ",paste(tab[pass==FALSE,check],collapse=", "));cat("STAGE12_ACCELEROMETER_INDEPENDENT_VALIDATION_PASS\n")
