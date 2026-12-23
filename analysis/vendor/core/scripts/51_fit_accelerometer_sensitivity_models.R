#!/usr/bin/env Rscript
args<-commandArgs(trailingOnly=TRUE);root<-normalizePath(args[[1]],mustWork=TRUE);run_id<-args[[2]]
suppressPackageStartupMessages({library(data.table);library(yaml);library(survey);library(splines);library(jsonlite)})
source(file.path(root,"scripts","stage4_utils.R"));source(file.path(root,"scripts","stage10_sensitivity_utils.R"))
options(stringsAsFactors=FALSE,warn=1,survey.lonely.psu="adjust")
gate<-function(script,token){z<-system2("Rscript",c(file.path(root,"scripts",script),root),stdout=TRUE,stderr=TRUE);if(!is.null(attr(z,"status"))||!any(grepl(token,z,fixed=TRUE)))stop("Upstream gate failed: ",script," | ",paste(z,collapse=" | "))}
gate("19_verify_exposure_freeze.R","EXPOSURE_FREEZE_GATE_PASS");gate("23_verify_stage5_domain_freeze.R","STAGE5_DOMAIN_FREEZE_GATE_PASS");gate("25_verify_stage6_covariate_mi_freeze.R","STAGE6_COVARIATE_MI_FREEZE_GATE_PASS");gate("28_validate_primary_fpc_models.R","STAGE7_INDEPENDENT_VALIDATION_PASS")
ct_path<-file.path(root,"config","stage12_accelerometer_sensitivity_contract.yml");ct<-read_yaml(ct_path);if(!identical(ct$status,"FROZEN_BEFORE_STAGE12_DXA_MODELS"))stop("Stage 12 contract is not frozen")
dd<-file.path(root,ct$outputs$derived_directory,run_id);curve_manifest<-fromJSON(file.path(dd,"curve_build_manifest.json"));if(!identical(curve_manifest$status,"CURVES_PASS"))stop("Curve build gate failed")
qc<-file.path(root,ct$outputs$qc_directory,run_id);dir.create(qc,recursive=TRUE,showWarnings=FALSE);td<-file.path(root,"results","tables");dir.create(td,recursive=TRUE,showWarnings=FALSE)

ref<-readRDS(file.path(root,"data_derived","stage4_exposure","stage4_fpca_objects.rds"));f<-as.data.table(readRDS(file.path(root,"data_derived","stage6_covariates_mi","mec_stage6_encoded_frame.rds")));s6<-read_yaml(file.path(root,"config","stage6_covariate_mi_contract_2026-08-27.yml"));primary_models<-readRDS(file.path(root,"data_derived","stage7_primary_models","primary_complete_case_models.rds"))
need<-c("cycle","SEQN","DXAEXSTS","DXATRTV","DXDTOPF","DXDTRPF","age_years_exam","sex_f","race_f","INDFMPIR","household_education_f","season_f","cycle_f","SDMVPSU","SDMVSTRA","WTMEC4YR");if(!all(need%in%names(f)))stop("Stage 6 frame lacks required fields: ",paste(setdiff(need,names(f)),collapse=","));if(anyDuplicated(f[,.(cycle,SEQN)]))stop("Stage 6 full frame keys are not unique")

design<-ref$design;A<-solve(crossprod(design$B),t(design$B));frozen_center<-ref$main$mean_curve;frozen_loadings<-ref$main$loadings
frozen_scale<-weighted_mean_sd(ref$main$scores,ref$meta$WTMEC4YR)
scenario_names<-names(ct$scenarios);component_names<-colnames(frozen_loadings);if(length(component_names)!=4L)stop("Frozen loading names invalid")
outcomes<-list(total_fat=list(y="DXDTOPF"),trunk_fat=list(y="DXDTRPF"));all_models<-list();coef_all<-list();joint_all<-list();diag_all<-list();stab_all<-list();score_all<-list();domain_all<-list();projected_all<-list()
read_curve<-function(nm){p<-file.path(dd,paste0(nm,"_curves.csv.gz"));z<-fread(cmd=paste("gzip -dc",shQuote(p)));if(anyDuplicated(z[,.(cycle,SEQN)])||ncol(z)!=290L)stop("Invalid curve file: ",nm);z}
for(nm in scenario_names){
  cw<-read_curve(nm);Y<-as.matrix(cw[,3:290]);storage.mode(Y)<-"double";if(ncol(Y)!=288L||any(!is.finite(Y))||any(Y<0))stop("Invalid curve values: ",nm)
  fitted<-(Y%*%t(A))%*%t(design$B);raw_projected<-sweep(fitted,2L,frozen_center,"-")%*%frozen_loadings
  z_projected<-sweep(sweep(raw_projected,2L,frozen_scale$mean,"-"),2L,frozen_scale$sd,"/");colnames(z_projected)<-paste0("fpc_svy_z",1:4)
  coords<-fitted%*%design$Q;rf0<-fit_fpca(coords,design$Q,ncomp=4L);al<-align_components(frozen_loadings,rf0$loadings,rf0$scores);v<-rf0$variance[al$assignment]
  stab_all[[nm]]<-data.table(scenario=nm,component=paste0("fPC",1:4),component_label=component_names,loading_correlation=al$correlations,score_correlation_projection_vs_refit=diag(cor(raw_projected,al$scores)),variance_explained_refit=v,cumulative_variance_refit=cumsum(v),max_subspace_angle_deg=max(subspace_angles(frozen_loadings,al$loadings)))
  alt<-cbind(cw[,.(cycle,SEQN)],as.data.table(z_projected));projected_all[[nm]]<-alt
  frozen_score_tab<-ref$scores[,c("cycle","SEQN",paste0("fpc_svy_z",1:4)),with=FALSE];ov<-merge(alt,frozen_score_tab,by=c("cycle","SEQN"),suffixes=c("_alt","_primary"))
  score_all[[nm]]<-rbindlist(lapply(1:4,function(j){
    xa<-ov[[paste0("fpc_svy_z",j,"_alt")]];xp<-ov[[paste0("fpc_svy_z",j,"_primary")]]
    data.table(scenario=nm,component=paste0("fPC",j),overlap_n=nrow(ov),correlation=cor(xa,xp),mean_absolute_difference=mean(abs(xa-xp)),max_absolute_difference=max(abs(xa-xp)))
  }))
  d<-copy(f);d[,paste0("fpc_svy_z",1:4):=NA_real_];ii<-match(paste(alt$cycle,alt$SEQN),paste(d$cycle,d$SEQN));if(anyNA(ii))stop("Alternative exposure key absent from full MEC frame: ",nm);for(j in 1:4)set(d,i=ii,j=paste0("fpc_svy_z",j),value=alt[[paste0("fpc_svy_z",j)]])
  d[,alt_exposure_eligible:=!is.na(fpc_svy_z1)&!is.na(fpc_svy_z2)&!is.na(fpc_svy_z3)&!is.na(fpc_svy_z4)]
  d[,alt_total_domain:=alt_exposure_eligible&(DXAEXSTS%in%1)&is.finite(DXDTOPF)&DXDTOPF>=0&DXDTOPF<=100]
  d[,alt_trunk_domain:=alt_exposure_eligible&(DXAEXSTS%in%1)&(DXATRTV%in%0)&is.finite(DXDTRPF)&DXDTRPF>=0&DXDTRPF<=100]
  ccvars<-c(paste0("fpc_svy_z",1:4),"age_years_exam","sex_f","race_f","INDFMPIR","household_education_f","season_f","cycle_f")
  d[,alt_total_cc:=alt_total_domain&complete.cases(.SD),.SDcols=ccvars];d[,alt_trunk_cc:=alt_trunk_domain&complete.cases(.SD),.SDcols=ccvars]
  desall<-make_stage10_design(d);mods<-list()
  for(onm in names(outcomes)){y<-outcomes[[onm]]$y;domain_var<-paste0("alt_",sub("_fat$","",onm),"_domain");cc_var<-paste0("alt_",sub("_fat$","",onm),"_cc");if(onm=="total_fat"){domain_var<-"alt_total_domain";cc_var<-"alt_total_cc"}else{domain_var<-"alt_trunk_domain";cc_var<-"alt_trunk_cc"}
    des<-desall[desall$variables[[cc_var]]%in%TRUE,];form<-as.formula(paste(y,"~",full_rhs(s6)));mod<-svyglm(form,design=des,family=gaussian());assert_model(mod,paste(nm,onm));mods[[onm]]<-mod
    zc<-extract_terms(mod,fpc_terms,nm,onm);setnames(zc,"analysis","scenario");coef_all[[paste(nm,onm)]]<-zc
    zj<-wald_terms(mod,fpc_terms);zj[,`:=`(scenario=nm,outcome=onm,n_domain=sum(desall$variables[[domain_var]]%in%TRUE),n_model=nrow(des$variables),design_df=degf(des),residual_df=mod$df.residual)];joint_all[[paste(nm,onm)]]<-zj
    zd<-model_diag(mod,nm,onm);setnames(zd,"analysis","scenario");diag_all[[paste(nm,onm)]]<-zd
    domain_all[[paste(nm,onm)]]<-data.table(scenario=nm,outcome=onm,n_exposure=sum(d$alt_exposure_eligible),n_domain=sum(d[[domain_var]]%in%TRUE),n_complete_case=sum(d[[cc_var]]%in%TRUE),weighted_domain_population=sum(d$WTMEC4YR[d[[domain_var]]%in%TRUE]))
  };all_models[[nm]]<-mods
}
coefs<-rbindlist(coef_all);joints<-rbindlist(joint_all);diags<-rbindlist(diag_all);stability<-rbindlist(stab_all);score_conc<-rbindlist(score_all);domains<-rbindlist(domain_all)
coefs[,p_fdr:=p.adjust(p_raw,"BH"),by=scenario];joints[,p_holm:=p.adjust(p_raw,"holm"),by=scenario]
prim<-rbindlist(lapply(names(primary_models),function(onm)data.table(outcome=onm,term=fpc_terms,primary_estimate=coef(primary_models[[onm]])[fpc_terms])))
coefs<-merge(coefs,prim,by=c("outcome","term"),all.x=TRUE);coefs[,`:=`(direction_concordant=sign(estimate)==sign(primary_estimate),absolute_difference_from_primary=abs(estimate-primary_estimate))]

if(!all(score_conc[scenario=="primary_reproduction"]$max_absolute_difference<as.numeric(ct$validation_gates$primary_score_max_absolute_error)))stop("Primary score reproduction gate failed")
pc<-coefs[scenario=="primary_reproduction"];if(max(pc$absolute_difference_from_primary)>as.numeric(ct$validation_gates$primary_model_max_absolute_coefficient_error))stop("Primary model reproduction gate failed")

files<-c(models=file.path(dd,"accelerometer_sensitivity_models.rds"),scores=file.path(dd,"accelerometer_sensitivity_projected_scores.rds"),coefs=file.path(td,"sensitivity_accelerometer_fpca_models.csv"),joint=file.path(td,"sensitivity_accelerometer_fpca_joint_tests.csv"),stability=file.path(qc,"accelerometer_fpca_stability.csv"),score_concordance=file.path(qc,"accelerometer_score_concordance.csv"),domains=file.path(qc,"accelerometer_domain_counts.csv"),diagnostics=file.path(qc,"accelerometer_model_diagnostics.csv"))
saveRDS(all_models,files["models"],compress="xz");saveRDS(projected_all,files["scores"],compress="xz");fwrite(coefs,files["coefs"]);fwrite(joints,files["joint"]);fwrite(stability,files["stability"]);fwrite(score_conc,files["score_concordance"]);fwrite(domains,files["domains"]);fwrite(diags,files["diagnostics"])
manifest<-list(status="MODELS_PASS_PENDING_INDEPENDENT_VALIDATION",run_id=run_id,generated_at=format(Sys.time(),"%Y-%m-%dT%H:%M:%S%z"),contract_sha256=sha256_file(ct_path),curve_manifest_sha256=sha256_file(file.path(dd,"curve_build_manifest.json")),primary_score_max_abs_error=max(score_conc[scenario=="primary_reproduction"]$max_absolute_difference),primary_model_max_abs_coefficient_error=max(pc$absolute_difference_from_primary),gmm_models_fitted=FALSE,output_sha256=as.list(setNames(vapply(files,sha256_file,character(1)),names(files))))
write_yaml(manifest,file.path(qc,"stage12_accelerometer_sensitivity_manifest.yml"));cat("STAGE12_ACCELEROMETER_MODELS_PASS\n")
