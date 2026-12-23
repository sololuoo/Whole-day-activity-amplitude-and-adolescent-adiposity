#!/usr/bin/env Rscript
args<-commandArgs(trailingOnly=TRUE);root<-normalizePath(if(length(args))args[[1]]else".",mustWork=TRUE)
source(file.path(root,"scripts","stage14_utils.R"));gate<-stage14_gate(root);source(file.path(root,"scripts","stage4_utils.R"));source(file.path(root,"scripts","stage10_sensitivity_utils.R"))
f<-as.data.table(readRDS(file.path(root,"data_derived","stage14_secondary_outcomes","mec_stage14_secondary_outcomes.rds")))
s6<-read_yaml(file.path(root,"config","stage6_covariate_mi_contract_2026-08-27.yml"));base_rhs<-stage14_rhs(s6)
out<-file.path(root,"data_derived","stage14_secondary_outcomes");tab<-file.path(root,"results","tables","stage14_secondary_outcomes");qc<-file.path(root,"results","qc","stage14_secondary_outcomes")
specs<-list(bmiz=list(y="bmi_z_cdc2000",domain="domain_bmiz",cc="domain_bmiz_cc",fam=gaussian(),exp=FALSE),whtr=list(y="whtr",domain="domain_whtr",cc="domain_whtr_cc",fam=gaussian(),exp=FALSE),obesity=list(y="obesity_official",domain="domain_obesity",cc="domain_obesity_cc",fam=quasipoisson(link="log"),exp=TRUE))
fit_one<-function(d,domain,y,fam,rhs,weight="WTMEC4YR"){desall<-stage14_design(d,weight);des<-desall[desall$variables[[domain]]%in%TRUE,];m<-svyglm(as.formula(paste(y,"~",rhs)),des,family=fam);stage14_assert_model(m,paste(y,domain));m}
coef_out<-list();joint_out<-list();k<-0L;j<-0L
add_result<-function(m,nm,label,exp=FALSE,terms=stage14_fpc_terms){k<<-k+1L;j<<-j+1L;coef_out[[k]]<<-stage14_extract(m,terms,label,nm,exp);joint_out[[j]]<<-cbind(data.table(analysis=label,outcome=nm),stage14_wald(m,terms))}

# Outcome-scale and extreme-observation sensitivities.
scale_specs<-list(bmiz_extended=list(outcome="bmiz",y="bmi_z_extended2022",domain="domain_bmiz_cc",fam=gaussian(),exp=FALSE),
 bmiz_pct_p95=list(outcome="bmiz",y="bmi_pct_p95",domain="domain_bmiz_cc",fam=gaussian(),exp=FALSE),
 bmiz_exclude_biv=list(outcome="bmiz",y="bmi_z_cdc2000",domain="domain_bmiz_cc_nobiv",fam=gaussian(),exp=FALSE),
 whtr_log=list(outcome="whtr",y="log_whtr",domain="domain_whtr_cc",fam=gaussian(),exp=FALSE),
 obesity_logit=list(outcome="obesity",y="obesity_official",domain="domain_obesity_cc",fam=quasibinomial(link="logit"),exp=TRUE))
f[,domain_bmiz_cc_nobiv:=domain_bmiz_cc & !(bmi_z_biv%in%TRUE)]
for(label in names(scale_specs)){sp<-scale_specs[[label]];m<-fit_one(f,sp$domain,sp$y,sp$fam,base_rhs);add_result(m,sp$outcome,label,sp$exp)}
f[,nonextreme_fpc:=rowSums(abs(as.matrix(.SD))>4,na.rm=TRUE)==0,.SDcols=stage14_fpc_terms]
for(nm in names(specs)){sp<-specs[[nm]];dvar<-paste0(sp$cc,"_nonextreme");f[,(dvar):=get(sp$cc)&nonextreme_fpc];m<-fit_one(f,dvar,sp$y,sp$fam,base_rhs);add_result(m,nm,"exclude_abs_fpc_gt4",sp$exp)}

# Pre-specified one-fPC-at-a-time nonlinearity tests: retain linear component and add two orthogonal nonlinear basis columns.
nonlin<-list()
for(nm in names(specs)){sp<-specs[[nm]]
 for(v in stage14_fpc_terms){d0<-f[get(sp$cc)==TRUE];w<-d0$WTMEC4YR;bs<-make_nonlinear_basis_spec(d0[[v]],w);B<-apply_nonlinear_basis(f[[v]],bs,paste0(v,"_basis"));cols<-colnames(B);f[,(cols):=as.data.table(B)]
  rhs<-paste(base_rhs,paste(cols,collapse=" + "),sep=" + ");m<-fit_one(f,sp$cc,sp$y,sp$fam,rhs);wt<-stage14_wald(m,cols)
  nonlin[[length(nonlin)+1L]]<-cbind(data.table(outcome=nm,fpc=v,analysis="natural_spline_3df",knots=paste(round(bs$knots,6),collapse=";")),wt)}}
nonlin<-rbindlist(nonlin);nonlin[,p_fdr_bh:=p.adjust(p_raw,"BH")];fwrite(nonlin,file.path(tab,"secondary_nonlinearity_tests.csv"))

# Sex and cycle heterogeneity; joint interaction is inferential, subgroup slopes are interpretive.
int_tables<-list();strat_tables<-list()
interaction_slopes<-function(m,ints,levels,group,nm,do_exp){b<-coef(m);V<-vcov(m);df<-m$df.residual
 rbindlist(lapply(seq_along(levels),function(ii)rbindlist(lapply(seq_along(stage14_fpc_terms),function(jj){
  L<-setNames(rep(0,length(b)),names(b));L[stage14_fpc_terms[jj]]<-1;if(ii==2L)L[ints[jj]]<-1
  est<-sum(L*b);se<-sqrt(as.numeric(t(L)%*%V%*%L));lo<-est+qt(.025,df)*se;hi<-est+qt(.975,df)*se
  data.table(analysis=paste0(group,"_interaction_contrast"),outcome=nm,term=stage14_fpc_terms[jj],estimate_link=est,se_link=se,lower_link=lo,upper_link=hi,
   p_raw=2*pt(abs(est/se),df,lower.tail=FALSE),residual_df=df,estimate=if(do_exp)exp(est)else est,lower_95=if(do_exp)exp(lo)else lo,upper_95=if(do_exp)exp(hi)else hi,scale=if(do_exp)"ratio"else"difference",group=group,level=levels[ii])
 }))))}
for(group in c("sex","cycle")){gvar<-if(group=="sex")"sex_f" else "cycle_f";level2<-if(group=="sex")"Female" else "2013-2014"
 rhs_int<-paste(c(sprintf("(%s)*%s",paste(stage14_fpc_terms,collapse=" + "),gvar),stage14_age_term(s6),"race_f","INDFMPIR","household_education_f","season_f",if(group=="sex")"cycle_f"else"sex_f"),collapse=" + ")
 for(nm in names(specs)){sp<-specs[[nm]];m<-fit_one(f,sp$cc,sp$y,sp$fam,rhs_int);ints<-paste0(stage14_fpc_terms,":",gvar,level2);wt<-stage14_wald(m,ints)
  int_tables[[length(int_tables)+1L]]<-cbind(data.table(group=group,outcome=nm),wt)
  levs<-if(group=="sex")c("Male","Female")else c("2011-2012","2013-2014")
  strat_tables[[length(strat_tables)+1L]]<-interaction_slopes(m,ints,levs,group,nm,sp$exp)}
}
ints<-rbindlist(int_tables);ints[,p_fdr_bh:=p.adjust(p_raw,"BH"),by=group]
fwrite(ints,file.path(tab,"secondary_interaction_joint_tests.csv"));fwrite(rbindlist(strat_tables),file.path(tab,"secondary_stratified_fpc_estimates.csv"))

coefs<-rbindlist(coef_out,fill=TRUE);joints<-rbindlist(joint_out,fill=TRUE);fwrite(coefs,file.path(tab,"secondary_outcome_scale_influence_estimates.csv"));fwrite(joints,file.path(tab,"secondary_outcome_scale_influence_joint_tests.csv"))
files<-c(scale=file.path(tab,"secondary_outcome_scale_influence_estimates.csv"),nonlinear=file.path(tab,"secondary_nonlinearity_tests.csv"),interaction=file.path(tab,"secondary_interaction_joint_tests.csv"),stratified=file.path(tab,"secondary_stratified_fpc_estimates.csv"))
write_yaml(list(status="PASS_PENDING_INDEPENDENT_VALIDATION",contract_sha256=gate$contract_sha256,
 caveat="Integer-age sensitivity is identical within the frozen exposure cohort because RIDEXAGM is 144-239 and RIDAGEYR is 12-19 for all 1830 participants",
 output_sha256=as.list(setNames(vapply(files,sha256_file,character(1)),names(files)))),file.path(qc,"sensitivity_manifest.yml"))
cat("STAGE14_SECONDARY_SENSITIVITIES_PASS\n")
