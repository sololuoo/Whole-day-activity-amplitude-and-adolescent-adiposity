#!/usr/bin/env Rscript
args<-commandArgs(trailingOnly=TRUE);root<-normalizePath(if(length(args))args[[1]]else".",mustWork=TRUE)
source(file.path(root,"scripts","stage14_utils.R"));gate<-stage14_gate(root);source(file.path(root,"scripts","stage4_utils.R"))
f<-as.data.table(readRDS(file.path(root,"data_derived","stage14_secondary_outcomes","mec_stage14_secondary_outcomes.rds")))
s6<-read_yaml(file.path(root,"config","stage6_covariate_mi_contract_2026-08-27.yml"));rhs<-stage14_rhs(s6)
out<-file.path(root,"data_derived","stage14_secondary_outcomes");tab<-file.path(root,"results","tables","stage14_secondary_outcomes");qc<-file.path(root,"results","qc","stage14_secondary_outcomes")
specs<-list(bmiz=list(y="bmi_z_cdc2000",domain="domain_bmiz",cc="domain_bmiz_cc",family=gaussian(),exp=FALSE,mi="mi_bmi_shared.rds"),
 whtr=list(y="whtr",domain="domain_whtr",cc="domain_whtr_cc",family=gaussian(),exp=FALSE,mi="mi_whtr.rds"),
 obesity=list(y="obesity_official",domain="domain_obesity",cc="domain_obesity_cc",family=quasipoisson(link="log"),exp=TRUE,mi="mi_bmi_shared.rds"))
full<-stage14_design(f);if(nrow(full$variables)!=19151L||degf(full)!=32L)stop("Full design invariant failed")
models<-list();coef_tabs<-list();joint_tabs<-list();diag_tabs<-list()
for(nm in names(specs)){sp<-specs[[nm]];des<-full[full$variables[[sp$cc]]%in%TRUE,];mod<-svyglm(as.formula(paste(sp$y,"~",rhs)),design=des,family=sp$family);stage14_assert_model(mod,nm);models[[nm]]<-mod
 ct<-stage14_extract(mod,stage14_fpc_terms,"complete_case_primary",nm,sp$exp);ct[,`:=`(n_domain=sum(f[[sp$domain]]),n_model=nrow(des$variables),design_df=degf(des))];coef_tabs[[nm]]<-ct
 jt<-stage14_wald(mod,stage14_fpc_terms);jt[,`:=`(analysis="complete_case_primary",outcome=nm,n_domain=sum(f[[sp$domain]]),n_model=nrow(des$variables))];joint_tabs[[nm]]<-jt
 w<-weights(des,type="sampling");mm<-model.matrix(mod);fit<-fitted(mod)
 diag_tabs[[nm]]<-data.table(outcome=nm,n=nrow(mm),design_df=degf(des),residual_df=mod$df.residual,model_columns=ncol(mm),model_rank=qr(mm)$rank,
  kish_n=sum(w)^2/sum(w^2),weight_max_share=max(w)/sum(w),condition_number=kappa(mm),fitted_min=min(fit),fitted_max=max(fit),
  modified_poisson_probability_outside_0_1=if(nm=="obesity")sum(fit<0|fit>1)else NA_integer_)
}
saveRDS(models,file.path(out,"secondary_primary_models.rds"),compress="xz")

# Covariate-only multiple-imputation sensitivity; outcome values and exposure scores are never imputed.
mi_results<-list();mi_coef<-list();mi_joint<-list()
for(nm in names(specs)){sp<-specs[[nm]];obj<-readRDS(file.path(out,sp$mi));mods<-vector("list",length(obj$completed));idx<-obj$completed[[1]]$full_row_index
 for(i in seq_along(obj$completed)){d<-copy(f);z<-obj$completed[[i]];if(!identical(idx,z$full_row_index))stop("MI row order changed")
  d[idx,INDFMPIR:=z$INDFMPIR];d[idx,household_education:=z$household_education]
  d[idx,household_education_f:=factor(z$household_education,levels=1:5,labels=c("Less than 9th grade","9th-11th grade","High school/GED","Some college/AA","College graduate or above"))]
  desall<-stage14_design(d);des<-desall[desall$variables[[sp$domain]]%in%TRUE,]
  mods[[i]]<-svyglm(as.formula(paste(sp$y,"~",rhs)),design=des,family=sp$family);stage14_assert_model(mods[[i]],paste(nm,i))}
 pool<-stage14_rubin_pool(mods,stage14_fpc_terms,sp$exp);mi_results[[nm]]<-pool
 z<-pool$coef;z[,`:=`(analysis="covariate_mi_sensitivity",outcome=nm,n_domain=sum(f[[sp$domain]]),n_model=sum(f[[sp$domain]]),m=length(mods))];mi_coef[[nm]]<-z
 z<-pool$joint;z[,`:=`(analysis="covariate_mi_sensitivity",outcome=nm,n_domain=sum(f[[sp$domain]]),n_model=sum(f[[sp$domain]]),m=length(mods))];mi_joint[[nm]]<-z}
saveRDS(mi_results,file.path(out,"secondary_mi_pooled_results.rds"),compress="xz")
coefs<-rbindlist(c(coef_tabs,mi_coef),fill=TRUE);coefs[,p_fdr_bh:=p.adjust(p_raw,"BH"),by=analysis]
joints<-rbindlist(c(joint_tabs,mi_joint),fill=TRUE);joints[,p_fdr_bh:=p.adjust(p_raw,"BH"),by=analysis]
fwrite(coefs,file.path(tab,"secondary_fpc_models.csv"));fwrite(joints,file.path(tab,"secondary_fpc_joint_tests.csv"));fwrite(rbindlist(diag_tabs),file.path(qc,"secondary_primary_model_diagnostics.csv"))
files<-c(models=file.path(out,"secondary_primary_models.rds"),mi=file.path(out,"secondary_mi_pooled_results.rds"),coefs=file.path(tab,"secondary_fpc_models.csv"),joint=file.path(tab,"secondary_fpc_joint_tests.csv"),diag=file.path(qc,"secondary_primary_model_diagnostics.csv"))
write_yaml(list(status="PASS_PENDING_INDEPENDENT_VALIDATION",contract_sha256=gate$contract_sha256,continuous_fpc_primary=TRUE,gmm_used=FALSE,
 output_sha256=as.list(setNames(vapply(files,sha256_file,character(1)),names(files)))),file.path(qc,"primary_model_manifest.yml"))
cat("STAGE14_SECONDARY_PRIMARY_MODELS_PASS\n")
