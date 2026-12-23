#!/usr/bin/env Rscript
args<-commandArgs(TRUE);cfg<-jsonlite::fromJSON(args[1]);src<-cfg$source_root;run<-cfg$run_root
setwd(run);source('benchmark_utils.R');source(file.path(src,'scripts/covariate_utils.R'))
suppressPackageStartupMessages({library(yaml);library(jsonlite)})
options(stringsAsFactors=FALSE,warn=1,survey.lonely.psu='adjust');set.seed(cfg$seed)
data.table::setDTthreads(2)
if(file.exists('results/ANALYSIS_COMPLETE.json'))stop('Refusing to overwrite completed run')
for(d in c('results','diagnostics','private_derived'))dir.create(d,showWarnings=FALSE,mode='0700')
sha<-function(p)strsplit(system2('sha256sum',shQuote(p),stdout=TRUE),'[[:space:]]+')[[1]][1]
rels<-c(names(cfg$expected_hashes),'data_derived/pax_stage2/pax_day_qc.csv','results/qc/stage4/trajectory_metrics.csv','data_derived/stage6_covariates_mi/mec_stage6_encoded_frame.rds','data_derived/stage6_covariates_mi/mi_total_fat.rds','data_derived/stage6_covariates_mi/mi_trunk_fat.rds','data_derived/stage8_selection_weights/selection_weights.rds','data_derived/stage7_primary_models/primary_complete_case_models.rds','config/stage6_covariate_mi_contract_2026-08-27.yml','config/exposure_freeze.yml','scripts/covariate_utils.R')
input_hash<-vapply(file.path(src,rels),sha,character(1));names(input_hash)<-rels
stopifnot(identical(unname(input_hash[names(cfg$expected_hashes)]),unname(unlist(cfg$expected_hashes))))
fwrite(data.table(file=rels,sha256=input_hash),'diagnostics/input_hashes.csv')
for(script in c('19_verify_exposure_freeze.R','23_verify_stage5_domain_freeze.R','25_verify_stage6_covariate_mi_freeze.R','30a_verify_selection_weight_freeze.R')) {
 z<-system2(file.path(R.home('bin'),'Rscript'),c(file.path(src,'scripts',script),src),stdout=TRUE,stderr=TRUE)
 cat(paste(z,collapse='\n'),'\n');if(!is.null(attr(z,'status')))stop('Frozen gate failure')
}
f<-as.data.table(readRDS(file.path(src,'data_derived/stage6_covariates_mi/mec_stage6_encoded_frame.rds')))
sc<-fread(file.path(src,'data_derived/stage4_exposure/fpca_scores.csv'));p<-fread('private_derived/person_mims_metrics.csv')
key<-function(z)paste(z$cycle,z$SEQN)
stopifnot(nrow(f)==cfg$expected_full_n,nrow(sc)==cfg$expected_exposure_n,nrow(p)==cfg$expected_exposure_n,!anyDuplicated(key(f)),!anyDuplicated(key(sc)),!anyDuplicated(key(p)),setequal(key(sc),key(p)),all(p$valid_days>=4))
si<-match(key(sc),key(f));pi<-match(key(sc),key(p));stopifnot(!anyNA(si),!anyNA(pi),setequal(si,which(f$exposure_eligible)))
for(v in fpc_terms)stopifnot(max(abs(f[[v]][si]-sc[[v]]))<1e-12)
p<-p[pi];assert_same_keys(sc,p)
norm<-list()
for(v in c('daily_mims','peak60_mims','daily_std1440')) {
 zz<-weighted_standardize(p[[v]],sc$WTMEC4YR);p[,(paste0(v,'_z')):=zz$z]
 norm[[v]]<-data.table(metric=v,weighted_mean=zz$mean,weighted_sd=zz$sd,reference_n=nrow(sc),reference_weight='WTMEC4YR exposure cohort')
}
fwrite(rbindlist(norm),'results/standardization_reference.csv')
for(v in setdiff(names(p),c('cycle','SEQN'))) {f[,(v):=NA_real_];set(f,si,v,p[[v]])}
stopifnot(!anyNA(f[exposure_eligible==TRUE,c('daily_mims_z','peak60_mims_z','daily_std1440_z'),with=FALSE]))
exvars<-c('daily_mims_z','peak60_mims_z',fpc_terms,'daily_std1440_z','mean_valid_minutes')
corr<-weighted_correlation(as.matrix(f[si,..exvars]),f$WTMEC4YR[si])
fwrite(as.data.table(corr,keep.rownames='metric'),'results/exposure_weighted_correlation.csv')
tm<-fread(file.path(src,'results/qc/stage4/trajectory_metrics.csv'));ti<-match(key(sc),key(tm));stopifnot(!anyNA(ti))
extra<-cbind(f[si,.(daily_mims,daily_std1440,peak60_mims,mean_valid_minutes,fpc_svy_z1)],curve_daily_equivalent=1440*tm$mean_mims[ti])
fwrite(as.data.table(weighted_correlation(extra,sc$WTMEC4YR),keep.rownames='metric'),'results/curve_vs_minute_metric_correlation.csv')
cat('EXPOSURE_ONLY_AUDIT_WRITTEN\n')
ct<-read_yaml(file.path(src,'config/stage6_covariate_mi_contract_2026-08-27.yml'))
kn<-as.numeric(unlist(ct$encoding$age$knots));bo<-as.numeric(unlist(ct$encoding$age$boundary_knots))
C<-sprintf('ns(age_years_exam,knots=c(%s),Boundary.knots=c(%s))*sex_f + race_f + INDFMPIR + household_education_f + season_f + cycle_f',paste(format(kn,digits=16),collapse=','),paste(format(bo,digits=16),collapse=','))
encode<-function(d) {
 d<-as.data.frame(d)
 d$sex_f<-relevel(factor(d$sex_f,levels=c('Male','Female')),'Male')
 d$race_f<-normalize_ridreth3_factor(d$race_f,'benchmark RIDRETH3')
 d$household_education_f<-relevel(factor(d$household_education_f,levels=c('Less than 9th grade','9th-11th grade','High school/GED','Some college/AA','College graduate or above')),'High school/GED')
 d$season_f<-relevel(factor(d$season_f,levels=c('Nov-Apr','May-Oct')),'Nov-Apr')
 d$cycle_f<-relevel(factor(d$cycle_f,levels=c('2011-2012','2013-2014')),'2011-2012');d
}
make_design<-function(d,wvar='WTMEC4YR')svydesign(ids=~SDMVPSU,strata=~SDMVSTRA,weights=as.formula(paste0('~',wvar)),nest=TRUE,data=encode(d))
full<-make_design(f);stopifnot(degf(full)==32)
spec<-list(total_fat=list(y='DXDTOPF',cc='domain_total_fat_cc',dom='domain_total_fat'),trunk_fat=list(y='DXDTRPF',cc='domain_trunk_fat_cc',dom='domain_trunk_fat'))
original<-readRDS(file.path(src,'data_derived/stage7_primary_models/primary_complete_case_models.rds'))
coefs<-list();joints<-list();audits<-list();vifs<-list();models<-list();replication<-list();samples<-list();mi_audits<-list()
fit_set<-function(des,sp,nm,scenario,volume='daily_mims_z',ids=c('M0','M1','M2','M3','M4'),replicate_original=FALSE) {
 mm<-list()
 for(id in ids) {
  mod<-svyglm(benchmark_formula(sp$y,C,id,volume),des,family=gaussian())
  guard<-model_sample_guard(mod,des,outcome=sp$y)
  stopifnot(qr(model.matrix(mod))$rank==ncol(model.matrix(mod)),mod$df.residual>0,identical(mod$survey.design$variables,des$variables))
  guard[,`:=`(scenario=scenario,outcome=nm,model=id,conclusion_and_covariate_values_identical=TRUE,weight_strata_psu_identical=TRUE)];samples[[paste(scenario,nm,id)]]<<-guard
  if(id=='M3'&&replicate_original) {
   old<-original[[nm]];stopifnot(identical(names(coef(mod)),names(coef(old))),mod$df.residual==old$df.residual)
   dif<-max(abs(coef(mod)-coef(old)));vdif<-max(abs(vcov(mod)-vcov(old)));cidif<-max(abs(coefficient_table(mod)$lower_95-coefficient_table(old)$lower_95));jdif<-max(abs(wald_block(mod,fpc_terms)$statistic-wald_block(old,fpc_terms)$statistic))
   if(max(dif,vdif,cidif,jdif)>cfg$replication_tolerance)stop('Original M3 replication failure')
   replication[[nm]]<<-data.table(outcome=nm,max_coef_difference=dif,max_vcov_difference=vdif,max_ci_difference=cidif,max_joint_F_difference=jdif,residual_df=mod$df.residual,status='PASS')
  }
  z<-coefficient_table(mod);z[,`:=`(scenario=scenario,outcome=nm,model=id,n=nrow(des$variables))];coefs[[paste(scenario,nm,id)]]<<-z
  dg<-diagnose_model(mod,des);dg$summary[,`:=`(scenario=scenario,outcome=nm,model=id)];audits[[paste(scenario,nm,id)]]<<-dg$summary
  if(nrow(dg$vif)){dg$vif[,`:=`(scenario=scenario,outcome=nm,model=id)];vifs[[paste(scenario,nm,id)]]<<-dg$vif}
  coefs[[paste(scenario,nm,id)]][,interpretation_status:='ESTIMABLE_ASSOCIATION_ONLY']
  unstable_design<-!is.finite(dg$summary$condition)||dg$summary$condition>cfg$design_condition_limit
  if(unstable_design)coefs[[paste(scenario,nm,id)]][,interpretation_status:='WITHHELD_NUMERIC_INSTABILITY']
  highv<-dg$vif[vif>cfg$high_vif_threshold]$term
  av<-intersect(c(volume,'peak60_mims_z',fpc_terms),colnames(model.matrix(mod)))
  if(length(av)>1){rc<-weighted_correlation(as.matrix(des$variables[,av,drop=FALSE]),as.numeric(weights(des,type='sampling')));diag(rc)<-0;highv<-union(highv,colnames(rc)[apply(abs(rc)>=cfg$high_correlation_threshold,2,any)])}
  coefs[[paste(scenario,nm,id)]][term%in%highv,interpretation_status:='HIGH_OVERLAP_NO_INDEPENDENT_INTERPRETATION']
  if(unstable_design)coefs[[paste(scenario,nm,id)]][,interpretation_status:='WITHHELD_NUMERIC_INSTABILITY']
  dg$influence[,`:=`(scenario=scenario,outcome=nm,model=id)];fwrite(dg$influence,file.path('private_derived',paste0('influence_',scenario,'_',nm,'_',id,'.csv')))
  blocks<-switch(id,M0=list(),M1=list(volume_vs_covariates=volume),M2=list(peak60_given_volume='peak60_mims_z',conventional_vs_covariates=c(volume,'peak60_mims_z')),M3=list(fpc_vs_covariates=fpc_terms),M4=list(fpc_given_conventional=fpc_terms,conventional_given_fpc=c(volume,'peak60_mims_z'),fpc234_given_conventional_fpc1=fpc_terms[2:4]))
  for(bn in names(blocks)) {
   jt<-as.data.table(wald_block(mod,blocks[[bn]],cfg$covariance_condition_limit,!unstable_design));jt[,`:=`(scenario=scenario,outcome=nm,model=id,comparison=bn,n=nrow(des$variables))];joints[[paste(scenario,nm,id,bn)]]<<-jt
  }
  mm[[id]]<-mod
 }
 mm
}
for(nm in names(spec)) {
 sp<-spec[[nm]];des<-full[full$variables[[sp$cc]]%in%TRUE,];stopifnot(nrow(des$variables)==cfg$expected_cc_n[[nm]])
 # Replicate original result before fitting the added-information models.
 prior<-svyglm(benchmark_formula(sp$y,C,'M3'),des)
 stopifnot(identical(names(coef(prior)),names(coef(original[[nm]]))),prior$df.residual==original[[nm]]$df.residual,max(abs(coef(prior)-coef(original[[nm]])))<cfg$replication_tolerance,max(abs(vcov(prior)-vcov(original[[nm]])))<cfg$replication_tolerance,max(abs(confint(prior)-confint(original[[nm]])))<cfg$replication_tolerance,abs(wald_block(prior,fpc_terms)$p_raw-wald_block(original[[nm]],fpc_terms)$p_raw)<cfg$replication_tolerance)
 models[[paste('complete_case',nm)]]<-fit_set(des,sp,nm,'complete_case',replicate_original=TRUE)
 models[[paste('wear_standardized',nm)]]<-fit_set(des,sp,nm,'wear_standardized',volume='daily_std1440_z',ids=c('M2','M4'))
 assert_same_keys(des$variables,models[[paste('complete_case',nm)]][['M4']]$survey.design$variables)
}
cat('COMPLETE_CASE_AND_WEAR_MODELS_PASS\n')
wt<-as.data.table(readRDS(file.path(src,'data_derived/stage8_selection_weights/selection_weights.rds')))
for(nm in names(spec)) {
 sp<-spec[[nm]];ww<-wt[outcome==nm];stopifnot(!anyDuplicated(ww$full_row_index),all(ww$full_row_index>=1&ww$full_row_index<=nrow(f)))
 assert_same_keys(f[ww$full_row_index],ww);stopifnot(all(is.finite(ww$combined_weight)),all(ww$combined_weight>0))
 d<-copy(f);d[,WT_SELECTION:=WTMEC4YR];set(d,ww$full_row_index,'WT_SELECTION',ww$combined_weight)
 dsall<-make_design(d,'WT_SELECTION');des<-dsall[dsall$variables[[sp$cc]]%in%TRUE,];stopifnot(nrow(des$variables)==cfg$expected_cc_n[[nm]])
 models[[paste('selection_weighted',nm)]]<-fit_set(des,sp,nm,'selection_weighted',ids=c('M2','M3','M4'))
 obj<-readRDS(file.path(src,'data_derived/stage6_covariates_mi',paste0('mi_',nm,'.rds')))
 stopifnot(length(obj$completed)==40)
 for(id in c('M2','M3','M4')) {
  imods<-vector('list',40);idx<-obj$completed[[1]]$full_row_index
  for(i in 1:40) {
   zi<-obj$completed[[i]];stopifnot(identical(idx,zi$full_row_index),setequal(idx,which(f[[sp$dom]])))
   di<-copy(f);set(di,idx,'INDFMPIR',zi$INDFMPIR)
   set(di,idx,'household_education_f',factor(zi$household_education,levels=1:5,labels=c('Less than 9th grade','9th-11th grade','High school/GED','Some college/AA','College graduate or above')))
   alld<-make_design(di);dd<-alld[alld$variables[[sp$dom]]%in%TRUE,]
   imods[[i]]<-svyglm(benchmark_formula(sp$y,C,id),dd,family=gaussian());stopifnot(imods[[i]]$df.residual>0,qr(model.matrix(imods[[i]]))$rank==ncol(model.matrix(imods[[i]])))
   mg<-model_sample_guard(imods[[i]],dd,outcome=sp$y);stopifnot(mg$n_actual==length(idx),identical(imods[[i]]$survey.design$variables,dd$variables))
   if(i>1)stopifnot(identical(names(coef(imods[[i]])),names(coef(imods[[1]]))))
   dg<-diagnose_model(imods[[i]],dd);dg$summary[,`:=`(scenario='multiple_imputation',outcome=nm,model=id,imputation=i,key_identical=mg$key_identical)];mi_audits[[paste(nm,id,i)]]<-dg$summary
  }
  block<-if(id=='M2')c('daily_mims_z','peak60_mims_z') else fpc_terms
  po<-pool_models(imods,block,cfg$covariance_condition_limit);actual_n<-nrow(model.frame(imods[[1]]));po$coef[,`:=`(scenario='multiple_imputation',outcome=nm,model=id,n=actual_n,m=40L,interpretation_status='BOUNDED_FROZEN_MI_SENSITIVITY')]
  recent<-rbindlist(mi_audits)[outcome==nm&model==id]
  if(any(!is.finite(recent$condition))||any(recent$condition>cfg$design_condition_limit)){po$joint[,`:=`(statistic=NA_real_,p_raw=NA_real_,status='WITHHELD_NUMERIC_INSTABILITY')];po$coef[,interpretation_status:='WITHHELD_NUMERIC_INSTABILITY']}
  coefs[[paste('MI',nm,id)]]<-po$coef
  po$joint[,`:=`(scenario='multiple_imputation',outcome=nm,model=id,comparison=if(id=='M4')'fpc_given_conventional' else if(id=='M3')'fpc_vs_covariates' else 'conventional_vs_covariates',n=sum(f[[sp$dom]]),m=40L)]
  joints[[paste('MI',nm,id)]]<-po$joint
  models[[paste('MI_pool',nm,id)]]<-po
 }
}
cat('MISSINGNESS_AND_SELECTION_SENSITIVITIES_PASS\n')
cc<-rbindlist(coefs,fill=TRUE);jj<-rbindlist(joints,fill=TRUE);dd<-rbindlist(audits,fill=TRUE);vv<-rbindlist(vifs,fill=TRUE)
# Only two main tests per scenario; no mixing primary and exploratory families.
jj[,p_holm_main:=NA_real_];jj[comparison=='fpc_given_conventional',p_holm_main:=p.adjust(p_raw,'holm'),by=scenario]
jj[,p_bh_exploratory:=NA_real_];jj[comparison!='fpc_given_conventional',p_bh_exploratory:=p.adjust(p_raw,'BH'),by=scenario]
cc[,p_bh_exposure_exploratory:=NA_real_];cc[term%in%c('daily_mims_z','daily_std1440_z','peak60_mims_z',fpc_terms),p_bh_exposure_exploratory:=p.adjust(p_raw,'BH'),by=scenario]
fwrite(cc,'results/all_model_coefficients.csv');fwrite(jj,'results/joint_tests.csv');fwrite(dd,'results/model_fit_and_sample_audit.csv');fwrite(vv,'diagnostics/weighted_vif.csv');fwrite(rbindlist(replication),'diagnostics/original_model_replication.csv');fwrite(rbindlist(samples,fill=TRUE),'diagnostics/model_common_sample_guard.csv');mia<-rbindlist(mi_audits);fwrite(mia,'diagnostics/mi_actual_sample_design_audit.csv')
fwrite(cc[term%in%c('daily_mims_z','daily_std1440_z','peak60_mims_z',fpc_terms)],'results/exposure_effects.csv')
cmp<-merge(dd[model=='M2',.(scenario,outcome,n,baseline_r2=weighted_r2_in_sample,baseline_rmse=weighted_rmse_in_sample)],dd[model=='M4',.(scenario,outcome,n,combined_r2=weighted_r2_in_sample,combined_rmse=weighted_rmse_in_sample)],by=c('scenario','outcome','n'))
cmp[,`:=`(delta_r2_in_sample=combined_r2-baseline_r2,delta_rmse_in_sample=combined_rmse-baseline_rmse)];fwrite(cmp,'results/within_sample_fit_change.csv')
saveRDS(models,'private_derived/benchmark_model_objects.rds',compress='xz')
endhash<-vapply(file.path(src,rels),sha,character(1));stopifnot(identical(unname(input_hash),unname(endhash)))
writeLines(capture.output(sessionInfo()),'results/sessionInfo.txt')
status<-list(status=if(any(jj$status=='WITHHELD_NUMERIC_INSTABILITY'))'PASS_WITH_INFERENCE_WITHHELD' else if(any(vv$vif>cfg$high_vif_threshold))'PASS_WITH_COLLINEARITY_WARNING' else 'PASS',environment=Sys.getenv('CONDA_DEFAULT_ENV'),utc=format(Sys.time(),tz='UTC',usetz=TRUE),full_n=nrow(f),exposure_n=nrow(sc),input_hashes_unchanged=TRUE,post_hoc=TRUE,prediction_validation_performed=FALSE,selection_weights_uncertainty='fixed; sensitivity only',mi_joint='Approximation matching frozen Stage7; sensitivity only; imputations exclude new MIMS predictors',high_collinearity_warning=any(vv$vif>cfg$high_vif_threshold),maximum_weighted_vif=max(vv$vif),minimum_residual_design_df=min(c(dd$residual_df,mia$residual_df)))
write_json(status,'results/ANALYSIS_COMPLETE.json',pretty=TRUE,auto_unbox=TRUE)
cat('BENCHMARK_ANALYSIS_COMPLETE_PASS\n')
