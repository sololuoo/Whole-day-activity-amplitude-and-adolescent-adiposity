#!/usr/bin/env Rscript
args<-commandArgs(trailingOnly=TRUE);root<-normalizePath(if(length(args))args[[1]]else".",mustWork=TRUE)
source(file.path(root,"scripts","stage14_utils.R"));gate<-stage14_gate(root);source(file.path(root,"scripts","stage4_utils.R"));suppressPackageStartupMessages(library(mice))
f<-as.data.table(readRDS(file.path(root,"data_derived","stage14_secondary_outcomes","mec_stage14_secondary_outcomes.rds")))
s6<-read_yaml(file.path(root,"config","stage6_covariate_mi_contract_2026-08-27.yml"));rhs<-stage14_rhs(s6)
out<-file.path(root,"data_derived","stage14_secondary_outcomes");tab<-file.path(root,"results","tables","stage14_secondary_outcomes");qc<-file.path(root,"results","qc","stage14_secondary_outcomes")
if(sum(f$eligible_age_primary)!=2636L||sum(f$exposure_eligible)!=1830L)stop("Selection target changed")
idx_age<-which(f$eligible_age_primary%in%TRUE);idx_exp<-which(f$exposure_eligible%in%TRUE)

# PAX selection has enough nonresponses for the pre-specified predictor set. A
# saturated second-stage anthropometry-response model would be event-starved.
z<-data.frame(full_row_index=idx_age,INDFMPIR=f$INDFMPIR[idx_age],household_education_f=ordered(f$household_education[idx_age],levels=1:5),
 BMXBMI=f$BMXBMI[idx_age],BMXWAIST=f$BMXWAIST[idx_age],age_years_exam=f$age_years_exam[idx_age],sex_f=f$sex_f[idx_age],race_f=f$race_f[idx_age],season_f=f$season_f[idx_age],
 log_WTMEC4YR=log(f$WTMEC4YR[idx_age]),strata_f=factor(f$SDMVSTRA[idx_age]),psu_code_f=factor(f$SDMVPSU[idx_age]),exposure_response=as.integer(f$exposure_eligible[idx_age]))
method<-setNames(rep("",ncol(z)),names(z));method[c("INDFMPIR","BMXBMI","BMXWAIST")]<-"pmm";method["household_education_f"]<-"polr"
pred<-matrix(0L,ncol(z),ncol(z),dimnames=list(names(z),names(z)));targets<-names(method)[method!=""];pred[targets,setdiff(names(z),"full_row_index")]<-1L;diag(pred)<-0L
where<-is.na(z);where[,method==""]<-FALSE
imp<-mice(z,m=40,maxit=20,method=method,predictorMatrix=pred,where=where,donors=5,seed=2026082403L,printFlag=FALSE,polr.to.loggedEvents=TRUE)
completed<-lapply(1:40,function(i){x<-complete(imp,i);data.frame(full_row_index=x$full_row_index,INDFMPIR=x$INDFMPIR,household_education=as.integer(x$household_education_f),BMXBMI=x$BMXBMI,BMXWAIST=x$BMXWAIST)})
form1<-exposure_eligible~age_years_exam+sex_f+race_f+INDFMPIR+household_education_f+season_f+cycle_f+BMXBMI+BMXWAIST
p1<-matrix(NA_real_,length(idx_age),40);coef_qc<-list()
for(i in 1:40){d<-copy(f);x<-completed[[i]];if(!identical(x$full_row_index,idx_age))stop("Selection MI row order changed")
 d[idx_age,`:=`(INDFMPIR=x$INDFMPIR,household_education=x$household_education,BMXBMI=x$BMXBMI,BMXWAIST=x$BMXWAIST)]
 d[,household_education_f:=factor(household_education,levels=1:5,labels=c("Less than 9th grade","9th-11th grade","High school/GED","Some college/AA","College graduate or above"))]
 desall<-stage14_design(d);dage<-desall[desall$variables$eligible_age_primary%in%TRUE,]
 m1<-svyglm(form1,dage,family=quasibinomial());stage14_assert_model(m1,paste0("PAX selection ",i))
 p1[,i]<-predict(m1,newdata=as.data.frame(d[idx_age]),type="response")
 coef_qc[[i]]<-data.table(imputation=i,stage="PAX",term=names(coef(m1)),estimate=coef(m1))}
if(any(!is.finite(p1))||any(p1<=0)||any(p1>=1))stop("Invalid PAX selection probabilities")
p1<-rowMeans(p1);base<-stage14_design(f);dage<-base[base$variables$eligible_age_primary%in%TRUE,]
prev1<-as.numeric(coef(svymean(~as.numeric(exposure_eligible),dage)))
raw_all<-prev1/p1[match(idx_exp,idx_age)];cut<-quantile(raw_all,c(.01,.99),names=FALSE);trim_all<-pmin(pmax(raw_all,cut[1]),cut[2])
wt_all<-data.table(full_row_index=idx_exp,SEQN=f$SEQN[idx_exp],p_stage1=p1[match(idx_exp,idx_age)],sw_raw=raw_all,trim_lo=cut[1],trim_hi=cut[2],sw_trimmed=trim_all,WTMEC4YR=f$WTMEC4YR[idx_exp],combined_weight=f$WTMEC4YR[idx_exp]*trim_all)
saveRDS(list(weights=wt_all,selection_mids=imp),file.path(out,"secondary_selection_weights.rds"),compress="xz");fwrite(rbindlist(coef_qc),file.path(qc,"secondary_propensity_coefficient_stability.csv"))
event_path<-file.path(qc,"secondary_selection_mi_logged_events.csv")
if(is.null(imp$loggedEvents))writeLines(character(),event_path)else fwrite(as.data.table(imp$loggedEvents),event_path)

# Balance is evaluated against the full age-target domain in every imputation.
wstats<-function(x,w){ok<-is.finite(x)&is.finite(w)&w>0;x<-x[ok];w<-w[ok];mu<-sum(w*x)/sum(w);c(mean=mu,var=sum(w*(x-mu)^2)/sum(w))}
smd<-function(xT,wT,xS,wS){a<-wstats(xT,wT);b<-wstats(xS,wS);den<-sqrt(mean(c(a["var"],b["var"])));if(is.finite(den)&&den>0)(b["mean"]-a["mean"])/den else 0}
balance<-list()
for(i in 1:40){d<-copy(f);x<-completed[[i]];d[idx_age,`:=`(INDFMPIR=x$INDFMPIR,household_education=x$household_education,BMXBMI=x$BMXBMI,BMXWAIST=x$BMXWAIST)]
 for(v in c("age_years_exam","INDFMPIR","BMXBMI","BMXWAIST"))balance[[length(balance)+1L]]<-data.table(imputation=i,variable=v,level="continuous",smd_before=smd(d[[v]][idx_age],d$WTMEC4YR[idx_age],d[[v]][idx_exp],d$WTMEC4YR[idx_exp]),smd_after=smd(d[[v]][idx_age],d$WTMEC4YR[idx_age],d[[v]][idx_exp],wt_all$combined_weight))
 for(v in c("RIAGENDR","RIDRETH3","household_education","RIDEXMON","cycle"))for(lev in sort(unique(d[[v]][idx_age]))){xt<-as.numeric(d[[v]][idx_age]==lev);xs<-as.numeric(d[[v]][idx_exp]==lev);balance[[length(balance)+1L]]<-data.table(imputation=i,variable=v,level=as.character(lev),smd_before=smd(xt,d$WTMEC4YR[idx_age],xs,d$WTMEC4YR[idx_exp]),smd_after=smd(xt,d$WTMEC4YR[idx_age],xs,wt_all$combined_weight))}}
balance<-rbindlist(balance);fwrite(balance,file.path(qc,"secondary_selection_balance_all_imputations.csv"));balance_summary<-balance[,.(median_abs_smd_before=median(abs(smd_before)),max_abs_smd_before=max(abs(smd_before)),median_abs_smd_after=median(abs(smd_after)),max_abs_smd_after=max(abs(smd_after))),by=.(variable,level)];fwrite(balance_summary,file.path(qc,"secondary_selection_balance_summary.csv"))

specs<-list(bmiz=list(y="bmi_z_cdc2000",domain="domain_bmiz_cc",fam=gaussian(),exp=FALSE),whtr=list(y="whtr",domain="domain_whtr_cc",fam=gaussian(),exp=FALSE),obesity=list(y="obesity_official",domain="domain_obesity_cc",fam=quasipoisson(link="log"),exp=TRUE))
ests<-list();joints<-list();diags<-list()
for(nm in names(specs)){sp<-specs[[nm]];d<-copy(f);d[,secondary_ipw:=WTMEC4YR];d[wt_all$full_row_index,secondary_ipw:=wt_all$combined_weight]
 desall<-stage14_design(d,"secondary_ipw");des<-desall[desall$variables[[sp$domain]]%in%TRUE,];m<-svyglm(as.formula(paste(sp$y,"~",rhs)),des,family=sp$fam);stage14_assert_model(m,paste0(nm,"_ipw"))
 ests[[nm]]<-stage14_extract(m,stage14_fpc_terms,"pax_selection_weighted_cc",nm,sp$exp);joints[[nm]]<-cbind(data.table(analysis="pax_selection_weighted_cc",outcome=nm),stage14_wald(m,stage14_fpc_terms))
 ww<-wt_all[full_row_index%in%which(f[[sp$domain]]%in%TRUE)];diags[[nm]]<-ww[,.(outcome=nm,n=.N,p1_min=min(p_stage1),sw_p50=median(sw_raw),sw_p99=quantile(sw_raw,.99),sw_max=max(sw_raw),lower_trimmed=mean(sw_raw<trim_lo[1]),upper_trimmed=mean(sw_raw>trim_hi[1]),base_kish=sum(WTMEC4YR)^2/sum(WTMEC4YR^2),ipw_kish=sum(combined_weight)^2/sum(combined_weight^2),max_weight_share=max(combined_weight)/sum(combined_weight))]}
fwrite(rbindlist(ests),file.path(tab,"secondary_selection_weighted_estimates.csv"));fwrite(rbindlist(joints),file.path(tab,"secondary_selection_weighted_joint_tests.csv"));fwrite(rbindlist(diags),file.path(qc,"secondary_selection_weight_diagnostics.csv"))
missing_response<-rbindlist(lapply(c(bmiz="domain_bmiz",whtr="domain_whtr",obesity="domain_obesity"),function(v){x<-f[exposure_eligible==TRUE];x[,.(outcome=v,available_n=sum(get(v)),missing_n=sum(!get(v)),weighted_available_pct=100*weighted.mean(as.numeric(get(v)),WTMEC4YR))]}))
fwrite(missing_response,file.path(qc,"secondary_outcome_availability.csv"))
files<-c(weights=file.path(out,"secondary_selection_weights.rds"),estimates=file.path(tab,"secondary_selection_weighted_estimates.csv"),diag=file.path(qc,"secondary_selection_weight_diagnostics.csv"),balance=file.path(qc,"secondary_selection_balance_summary.csv"))
write_yaml(list(status="PASS_PENDING_INDEPENDENT_VALIDATION",estimated_weights_treated_as_fixed=TRUE,selection_stage="PAX only",second_stage_omitted_reason="21 BMI and 53 WHtR unavailable observations cannot support the full predictor set",contract_sha256=gate$contract_sha256,
 output_sha256=as.list(setNames(vapply(files,sha256_file,character(1)),names(files)))),file.path(qc,"selection_weight_manifest.yml"))
cat("STAGE14_SECONDARY_SELECTION_WEIGHTED_PASS\n")
