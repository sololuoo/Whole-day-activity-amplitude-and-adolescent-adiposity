#!/usr/bin/env Rscript
args<-commandArgs(trailingOnly=TRUE);root<-normalizePath(if(length(args))args[[1]] else ".",mustWork=TRUE)
source(file.path(root,"scripts","stage4_utils.R"))
source(file.path(root,"scripts","covariate_utils.R"))
options(stringsAsFactors=FALSE,warn=1,survey.lonely.psu="adjust")
suppressPackageStartupMessages({library(data.table);library(yaml);library(survey);library(mice);library(jsonlite)})
run_gate<-function(s,t){z<-system2("Rscript",c(file.path(root,"scripts",s),root),stdout=TRUE,stderr=TRUE);if(!any(grepl(t,z,fixed=TRUE)))stop("Gate failed: ",s)}
run_gate("19_verify_exposure_freeze.R","EXPOSURE_FREEZE_GATE_PASS");run_gate("23_verify_stage5_domain_freeze.R","STAGE5_DOMAIN_FREEZE_GATE_PASS");run_gate("25_verify_stage6_covariate_mi_freeze.R","STAGE6_COVARIATE_MI_FREEZE_GATE_PASS");run_gate("28_validate_primary_fpc_models.R","STAGE7_INDEPENDENT_VALIDATION_PASS")
out<-file.path(root,"data_derived","stage8_selection_weights");qc<-file.path(root,"results","qc","stage8_selection_weights")
dir.create(out,recursive=TRUE,showWarnings=FALSE);dir.create(qc,recursive=TRUE,showWarnings=FALSE)
f<-as.data.table(readRDS(file.path(root,"data_derived","stage6_covariates_mi","mec_stage6_encoded_frame.rds")))
stopifnot(nrow(f)==19151L,anyDuplicated(f[,.(cycle,SEQN)])==0L,sum(f$eligible_age_primary)==2636L,sum(f$exposure_eligible)==1830L)

contract<-list(version="1.0.0",status="FROZEN_BEFORE_SELECTION_WEIGHTED_OUTCOME_MODELS",
  target_population="NHANES 2011-2014 MEC participants aged 144-239 months",
  factorization="Pr(valid PAX trajectory | baseline covariates) multiplied by Pr(valid outcome | valid PAX trajectory, baseline covariates, frozen fPC1-fPC4)",
  stage1_response="exposure_eligible",stage2_responses=list(total_fat="domain_total_fat",trunk_fat="domain_trunk_fat"),
  baseline_predictors=list("age_years_exam linear","sex","RIDRETH3 six-category","INDFMPIR linear","five-level household education","season","cycle","BMXBMI linear","BMXWAIST linear"),
  stage2_additional_predictors=as.list(paste0("fpc_svy_z",1:4)),
  propensity_estimation="survey-weighted quasibinomial logistic regression; 40 covariate imputations; participant probability averaged across imputations",
  predictor_missing_data=list(m=40,maxit=20,methods=list(INDFMPIR="pmm donors=5",household_education="polr",BMXBMI="pmm donors=5",BMXWAIST="pmm donors=5"),never_imputed=list("selection responses","DXA values","PAX trajectory","fPC scores","design variables"),note="cycle omitted from MICE predictor matrix because cycle is exactly encoded by cycle-specific SDMVSTRA; cycle remains explicit in propensity regressions"),
  stabilization="marginal survey-weighted stage-specific response probabilities",
  truncation="1st and 99th unweighted percentiles of the stabilized selection factor within each outcome domain; truncate before multiplying WTMEC4YR",
  primary_selection_sensitivity="selection-weighted complete-case continuous-fPC outcome model",
  combined_sensitivity="selection-weighted 40-fold covariate-MI outcome model; estimated propensity weights treated as fixed",
  limitations=list("MAR/selection exchangeability conditional on measured predictors","positivity","fixed estimated weights do not propagate propensity-model uncertainty","cannot recover selection on unmeasured DXA exclusion reasons"),
  gmm_used=FALSE,random_seed=20260815)
contract_path<-file.path(root,"config","stage8_selection_weight_contract_2026-08-27.yml")
contract_tmp<-tempfile(fileext=".yml");write_yaml(contract,contract_tmp)
if(file.exists(contract_path)){
 if(!identical(sha256_file(contract_path),sha256_file(contract_tmp)))stop("Existing selection contract differs; dated amendment required")
}else file.copy(contract_tmp,contract_path,overwrite=FALSE)
unlink(contract_tmp)

encode_refs<-function(d){
 d$sex_f<-relevel(factor(d$RIAGENDR,levels=1:2,labels=c("Male","Female")),ref="Male")
 d$race_f<-encode_ridreth3(d$RIDRETH3,"selection-model RIDRETH3")
 d$household_education_f<-relevel(factor(d$household_education,levels=1:5,labels=c("Less than 9th grade","9th-11th grade","High school/GED","Some college/AA","College graduate or above")),ref="High school/GED")
 d$season_f<-relevel(factor(d$RIDEXMON,levels=1:2,labels=c("Nov-Apr","May-Oct")),ref="Nov-Apr")
 d$cycle_f<-relevel(factor(d$cycle,levels=c("G","H"),labels=c("2011-2012","2013-2014")),ref="2011-2012");d
}
f<-as.data.table(encode_refs(as.data.frame(f)))
idx_age<-which(f$eligible_age_primary%in%TRUE)
z<-data.frame(full_row_index=idx_age,INDFMPIR=f$INDFMPIR[idx_age],household_education_f=ordered(f$household_education[idx_age],levels=1:5),
 BMXBMI=f$BMXBMI[idx_age],BMXWAIST=f$BMXWAIST[idx_age],age_years_exam=f$age_years_exam[idx_age],sex_f=f$sex_f[idx_age],race_f=f$race_f[idx_age],season_f=f$season_f[idx_age],
 log_WTMEC4YR=log(f$WTMEC4YR[idx_age]),strata_f=factor(f$SDMVSTRA[idx_age]),psu_code_f=factor(f$SDMVPSU[idx_age]),
 exposure_response=as.integer(f$exposure_eligible[idx_age]),total_response=as.integer(f$domain_total_fat[idx_age]),trunk_response=as.integer(f$domain_trunk_fat[idx_age]))
method<-setNames(rep("",ncol(z)),names(z));method[c("INDFMPIR","BMXBMI","BMXWAIST")]<-"pmm";method["household_education_f"]<-"polr"
pred<-matrix(0L,ncol(z),ncol(z),dimnames=list(names(z),names(z)));targets<-names(method)[method!=""]
predictors<-setdiff(names(z),"full_row_index");pred[targets,predictors]<-1L;diag(pred)<-0L
where<-is.na(z);where[,method==""]<-FALSE
imp<-mice(z,m=40,maxit=20,method=method,predictorMatrix=pred,where=where,donors=5,seed=contract$random_seed,printFlag=FALSE,polr.to.loggedEvents=TRUE)
completed<-lapply(seq_len(imp$m),function(i){x<-complete(imp,i);data.frame(full_row_index=x$full_row_index,INDFMPIR=x$INDFMPIR,household_education=as.integer(x$household_education_f),BMXBMI=x$BMXBMI,BMXWAIST=x$BMXWAIST)})
saveRDS(list(mids=imp,completed=completed),file.path(out,"selection_predictor_mi.rds"),compress="xz")

form1<-exposure_eligible~age_years_exam+sex_f+race_f+INDFMPIR+household_education_f+season_f+cycle_f+BMXBMI+BMXWAIST
form2_total<-domain_total_fat~age_years_exam+sex_f+race_f+INDFMPIR+household_education_f+season_f+cycle_f+BMXBMI+BMXWAIST+fpc_svy_z1+fpc_svy_z2+fpc_svy_z3+fpc_svy_z4
form2_trunk<-update(form2_total,domain_trunk_fat~.)
p1<-matrix(NA_real_,nrow=length(idx_age),ncol=40);idx_exp_global<-which(f$exposure_eligible%in%TRUE);p2t<-matrix(NA_real_,nrow=length(idx_exp_global),ncol=40);p2r<-p2t
coef_qc<-list();completed_frames<-vector("list",40)
for(i in 1:40){
 d<-copy(f);x<-completed[[i]];stopifnot(identical(x$full_row_index,idx_age));d[idx_age,`:=`(INDFMPIR=x$INDFMPIR,household_education=x$household_education,BMXBMI=x$BMXBMI,BMXWAIST=x$BMXWAIST)]
 d<-as.data.table(encode_refs(as.data.frame(d)));completed_frames[[i]]<-d[idx_age,.(full_row_index=.I,INDFMPIR,household_education,BMXBMI,BMXWAIST)]
 des_all<-svydesign(ids=~SDMVPSU,strata=~SDMVSTRA,weights=~WTMEC4YR,nest=TRUE,data=as.data.frame(d))
 dage<-des_all[des_all$variables$eligible_age_primary%in%TRUE,];dexp<-des_all[des_all$variables$exposure_eligible%in%TRUE,]
 m1<-svyglm(form1,design=dage,family=quasibinomial());mt<-svyglm(form2_total,design=dexp,family=quasibinomial());mr<-svyglm(form2_trunk,design=dexp,family=quasibinomial())
 p1[,i]<-as.numeric(predict(m1,newdata=as.data.frame(d[idx_age]),type="response"));p2t[,i]<-as.numeric(predict(mt,newdata=as.data.frame(d[idx_exp_global]),type="response"));p2r[,i]<-as.numeric(predict(mr,newdata=as.data.frame(d[idx_exp_global]),type="response"))
 coef_qc[[length(coef_qc)+1L]]<-rbindlist(list(data.table(imputation=i,stage="PAX",term=names(coef(m1)),estimate=coef(m1)),data.table(imputation=i,stage="DXA_total",term=names(coef(mt)),estimate=coef(mt)),data.table(imputation=i,stage="DXA_trunk",term=names(coef(mr)),estimate=coef(mr))))
}
if(any(!is.finite(c(p1,p2t,p2r)))||any(c(p1,p2t,p2r)<=0)||any(c(p1,p2t,p2r)>=1))stop("Invalid propensity predictions")
p1avg<-rowMeans(p1);p2tavg<-rowMeans(p2t);p2ravg<-rowMeans(p2r)
base_des<-svydesign(ids=~SDMVPSU,strata=~SDMVSTRA,weights=~WTMEC4YR,nest=TRUE,data=as.data.frame(f))
dage0<-base_des[base_des$variables$eligible_age_primary%in%TRUE,];dexp0<-base_des[base_des$variables$exposure_eligible%in%TRUE,]
prev1<-as.numeric(coef(svymean(~as.numeric(exposure_eligible),dage0)))
prev2t<-as.numeric(coef(svymean(~as.numeric(domain_total_fat),dexp0)));prev2r<-as.numeric(coef(svymean(~as.numeric(domain_trunk_fat),dexp0)))
weight_one<-function(domain,p2avg,prev2,label){
 idx_dom<-which(f[[domain]]%in%TRUE);a<-match(idx_dom,idx_age);e<-match(idx_dom,idx_exp_global)
 sw1<-prev1/p1avg[a];sw2<-prev2/p2avg[e];raw<-sw1*sw2;cut<-quantile(raw,c(.01,.99),names=FALSE,type=7);trim<-pmin(pmax(raw,cut[1]),cut[2]);combined<-f$WTMEC4YR[idx_dom]*trim
 data.table(outcome=label,full_row_index=idx_dom,cycle=f$cycle[idx_dom],SEQN=f$SEQN[idx_dom],p_stage1=p1avg[a],p_stage2=p2avg[e],sw_stage1=sw1,sw_stage2=sw2,sw_raw=raw,trim_lower=cut[1],trim_upper=cut[2],sw_trimmed=trim,WTMEC4YR=f$WTMEC4YR[idx_dom],combined_weight=combined)
}
wt<-rbindlist(list(weight_one("domain_total_fat",p2tavg,prev2t,"total_fat"),weight_one("domain_trunk_fat",p2ravg,prev2r,"trunk_fat")))
saveRDS(wt,file.path(out,"selection_weights.rds"),compress="xz")
fwrite(rbindlist(coef_qc),file.path(qc,"stage8_propensity_coefficient_stability.csv"))

weight_diag<-wt[,.(domain_n=.N,p1_min=min(p_stage1),p1_p01=quantile(p_stage1,.01),p1_median=median(p_stage1),p2_min=min(p_stage2),p2_p01=quantile(p_stage2,.01),p2_median=median(p_stage2),
 sw_raw_min=min(sw_raw),sw_raw_p50=median(sw_raw),sw_raw_p95=quantile(sw_raw,.95),sw_raw_p99=quantile(sw_raw,.99),sw_raw_max=max(sw_raw),trim_lower=trim_lower[1],trim_upper=trim_upper[1],
 fraction_lower_trimmed=mean(sw_raw<trim_lower[1]),fraction_upper_trimmed=mean(sw_raw>trim_upper[1]),base_kish=(sum(WTMEC4YR)^2/sum(WTMEC4YR^2)),adjusted_kish=(sum(combined_weight)^2/sum(combined_weight^2)),max_combined_weight_share=max(combined_weight)/sum(combined_weight)),by=outcome]
fwrite(weight_diag,file.path(qc,"stage8_selection_weight_diagnostics.csv"))

wstats<-function(x,w){ok<-is.finite(x)&is.finite(w)&w>0;x<-x[ok];w<-w[ok];mu<-sum(w*x)/sum(w);va<-sum(w*(x-mu)^2)/sum(w);c(mean=mu,var=va)}
smd_num<-function(xT,wT,xS,wS){a<-wstats(xT,wT);b<-wstats(xS,wS);(b["mean"]-a["mean"])/sqrt(mean(c(a["var"],b["var"]))) }
balance_rows<-list()
for(i in 1:40){
 d<-copy(f);x<-completed[[i]];d[idx_age,`:=`(INDFMPIR=x$INDFMPIR,household_education=x$household_education,BMXBMI=x$BMXBMI,BMXWAIST=x$BMXWAIST)]
 for(label in c("total_fat","trunk_fat")){
  ww<-wt[outcome==label];idxS<-ww$full_row_index;idxT<-idx_age
  for(v in c("age_years_exam","INDFMPIR","BMXBMI","BMXWAIST"))balance_rows[[length(balance_rows)+1L]]<-data.table(imputation=i,outcome=label,variable=v,level="continuous",smd_before=smd_num(d[[v]][idxT],d$WTMEC4YR[idxT],d[[v]][idxS],d$WTMEC4YR[idxS]),smd_after=smd_num(d[[v]][idxT],d$WTMEC4YR[idxT],d[[v]][idxS],ww$combined_weight))
  for(v in c("RIAGENDR","RIDRETH3","household_education","RIDEXMON","cycle"))for(lev in sort(unique(d[[v]][idxT]))){xt<-as.numeric(d[[v]][idxT]==lev);xs<-as.numeric(d[[v]][idxS]==lev);balance_rows[[length(balance_rows)+1L]]<-data.table(imputation=i,outcome=label,variable=v,level=as.character(lev),smd_before=smd_num(xt,d$WTMEC4YR[idxT],xs,d$WTMEC4YR[idxS]),smd_after=smd_num(xt,d$WTMEC4YR[idxT],xs,ww$combined_weight))}
 }
}
bal<-rbindlist(balance_rows);fwrite(bal,file.path(qc,"stage8_balance_all_imputations.csv"))
bal_sum<-bal[,.(median_abs_smd_before=median(abs(smd_before)),max_abs_smd_before=max(abs(smd_before)),median_abs_smd_after=median(abs(smd_after)),max_abs_smd_after=max(abs(smd_after))),by=.(outcome,variable,level)]
fwrite(bal_sum,file.path(qc,"stage8_balance_summary.csv"))

# fPC balance for the conditional DXA-response stage.
fpcbal<-rbindlist(lapply(c("total_fat","trunk_fat"),function(label){
 ww<-wt[outcome==label]
 idxS<-ww$full_row_index;idxT<-idx_exp_global;aT<-match(idxT,idx_age)
 wT<-f$WTMEC4YR[idxT]*(prev1/p1avg[aT])
 rbindlist(lapply(paste0("fpc_svy_z",1:4),function(v){
  data.table(outcome=label,variable=v,
   smd_before=smd_num(f[[v]][idxT],f$WTMEC4YR[idxT],f[[v]][idxS],f$WTMEC4YR[idxS]),
   smd_after=smd_num(f[[v]][idxT],wT,f[[v]][idxS],ww$combined_weight))
 }))
}))
fwrite(fpcbal,file.path(qc,"stage8_fpc_balance.csv"))

events<-if(is.null(imp$loggedEvents))data.table()else as.data.table(imp$loggedEvents);fwrite(events,file.path(qc,"stage8_mice_logged_events.csv"))
files<-c(mi=file.path(out,"selection_predictor_mi.rds"),weights=file.path(out,"selection_weights.rds"))
manifest<-list(status="PASS_PENDING_INDEPENDENT_VALIDATION",weighted_outcome_models_fitted=FALSE,generated_at=format(Sys.time(),"%Y-%m-%dT%H:%M:%S%z"),contract_sha256=sha256_file(contract_path),
 full_mec_n=nrow(f),age_target_n=length(idx_age),exposure_n=length(idx_exp_global),total_domain_n=sum(f$domain_total_fat),trunk_domain_n=sum(f$domain_trunk_fat),m=40,prev_stage1=prev1,prev_stage2_total=prev2t,prev_stage2_trunk=prev2r,
 output_sha256=as.list(setNames(vapply(files,sha256_file,character(1)),names(files))))
write_yaml(manifest,file.path(qc,"stage8_selection_weight_manifest.yml"));cat("STAGE8_SELECTION_WEIGHT_BUILD_PASS\n")
