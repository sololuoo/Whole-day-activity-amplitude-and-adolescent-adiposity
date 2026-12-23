#!/usr/bin/env Rscript
args<-commandArgs(trailingOnly=TRUE);root<-normalizePath(if(length(args))args[[1]]else".",mustWork=TRUE)
source(file.path(root,"scripts","stage4_utils.R"));source(file.path(root,"scripts","stage11_gmm_dxa_utils.R"))
options(stringsAsFactors=FALSE,warn=1,survey.lonely.psu="adjust")
suppressPackageStartupMessages({library(data.table);library(yaml);library(survey);library(jsonlite)})
run_gate_token(root,"45_verify_gmm_dxa_prerequisites.R","GMM_DXA_PREREQUISITE_GATE_PASS")
ct<-read_gmm_dxa_contract(root);cv<-read_yaml(file.path(root,"config","stage6_covariate_mi_contract_2026-08-27.yml"));knots<-as.numeric(unlist(cv$encoding$age$knots));bounds<-as.numeric(unlist(cv$encoding$age$boundary_knots))
f<-as.data.table(readRDS(file.path(root,"data_derived","stage6_covariates_mi","mec_stage6_encoded_frame.rds")));f[,profile_id_analysis:=profile_id]
out<-file.path(root,ct$outputs$derived_directory);qc<-file.path(root,ct$outputs$directory);tabdir<-file.path(root,"results","tables")
dir.create(out,recursive=TRUE,showWarnings=FALSE);dir.create(qc,recursive=TRUE,showWarnings=FALSE);dir.create(tabdir,recursive=TRUE,showWarnings=FALSE)
specs<-list(total_fat=list(y="DXDTOPF",cc="domain_total_fat_cc"),trunk_fat=list(y="DXDTRPF",cc="domain_trunk_fat_cc"))

fit_set<-function(frame,analysis,type,extra=NULL){desall<-make_gmm_design(frame);ans<-list();mods<-list();support<-list()
  for(nm in names(specs)){sp<-specs[[nm]];keep<-desall$variables[[sp$cc]]%in%TRUE;if(!is.null(extra))keep<-keep&extra(desall$variables);des<-desall[keep,]
    mod<-svyglm(make_gmm_formula(sp$y,type,knots,bounds),design=des,family=gaussian());mm<-model.matrix(mod)
    if(mod$df.residual<=0||qr(mm)$rank!=ncol(mm))stop("Invalid GMM-DXA model: ",analysis,"/",nm)
    rr<-extract_model_results(mod,des,type,analysis,nm);ans[[nm]]<-rr;mods[[nm]]<-mod
    cc<-as.data.table(des$variables)[,.(n=.N,weighted_fraction=sum(WTMEC4YR)/sum(des$variables$WTMEC4YR),mean_max_posterior=mean(max_posterior)),by=.(profile_id,profile_label)]
    cc[,`:=`(analysis=analysis,outcome=nm,residual_df=mod$df.residual,design_df=degf(des))];support[[nm]]<-cc
  };list(results=ans,models=mods,support=rbindlist(support))}

modal<-fit_set(f,"modal_complete_case","modal")
if(any(modal$support$n<as.numeric(ct$support_gates$minimum_unweighted_n_per_profile_in_modal_complete_case))||any(modal$support$weighted_fraction<as.numeric(ct$support_gates$minimum_survey_weighted_fraction_per_profile_in_modal_complete_case)))stop("Modal class support gate failed")
uncertain<-fit_set(f,"modal_pmax_ge_070","modal",function(d)!is.na(d$max_posterior)&d$max_posterior>=as.numeric(ct$analyses$modal_pmax_ge_070$threshold_inclusive))
soft<-fit_set(f,"posterior_probability_soft","soft")

B<-ct$analyses$pseudo_class$draws;seed0<-ct$analyses$pseudo_class$seed;idx<-which(complete.cases(f[,.(posterior_1,posterior_2,posterior_3)]));draws<-matrix(NA_integer_,nrow(f),B)
for(b in seq_len(B)){set.seed(seed0+b);u<-runif(length(idx));p1<-f$posterior_1[idx];p12<-p1+f$posterior_2[idx];draws[idx,b]<-ifelse(u<=p1,1L,ifelse(u<=p12,2L,3L))}
worker<-function(b){d<-copy(f);d[,profile_id_analysis:=draws[,b]];desall<-make_gmm_design(d);outb<-list()
  for(nm in names(specs)){sp<-specs[[nm]];des<-desall[desall$variables[[sp$cc]]%in%TRUE,];mod<-svyglm(make_gmm_formula(sp$y,"modal",knots,bounds),design=des,family=gaussian());rr<-extract_model_results(mod,des,"modal","pseudo_class_200",nm)
    rr$support<-as.data.table(des$variables)[,.N,by=profile_id][,.(min_class_n=min(N),max_class_n=max(N))];outb[[nm]]<-rr};outb}
cores<-min(12L,parallel::detectCores(logical=FALSE));pres<-parallel::mclapply(seq_len(B),worker,mc.cores=cores,mc.preschedule=TRUE,mc.set.seed=FALSE)

pool_pseudo<-function(nm){rr<-lapply(pres,`[[`,nm);Q<-do.call(rbind,lapply(rr,`[[`,"coef"));U<-lapply(rr,`[[`,"vcov");dfcom<-min(vapply(rr,`[[`,numeric(1),"residual_df"));gl<-pool_multivariate(Q,U,dfcom);gl[,`:=`(analysis="pseudo_class_200",outcome=nm,n_model=sum(f[[specs[[nm]]$cc]]%in%TRUE),design_df=32L,residual_df=dfcom)]
  mt<-rbindlist(lapply(seq_along(rr),function(i)copy(rr[[i]]$means)[,draw:=i]));means<-mt[,{z<-pool_scalar(estimate,se^2,dfcom);as.data.table(z)},by=.(analysis,outcome,profile_id,profile_label)]
  pt<-rbindlist(lapply(seq_along(rr),function(i)copy(rr[[i]]$pairs)[,draw:=i]));pairs<-pt[,{z<-pool_scalar(estimate,se^2,dfcom);as.data.table(z)},by=.(analysis,outcome,profile_a,label_a,profile_b,label_b,is_reference_contrast)]
  sup<-rbindlist(lapply(seq_along(rr),function(i)data.table(draw=i,min_class_n=rr[[i]]$support$min_class_n,max_class_n=rr[[i]]$support$max_class_n,outcome=nm,analysis="pseudo_class_200")))
  list(global=gl,means=means,pairs=pairs,support=sup,Q=Q,U=U)}
pp<-lapply(names(specs),pool_pseudo);names(pp)<-names(specs)

base_sets<-list(modal,uncertain,soft);globals<-rbindlist(c(lapply(base_sets,function(z)rbindlist(lapply(z$results,`[[`,"global"))),lapply(pp,`[[`,"global")),fill=TRUE)
means<-rbindlist(c(lapply(base_sets,function(z)rbindlist(lapply(z$results,`[[`,"means"))),lapply(pp,`[[`,"means")),fill=TRUE)
pairs<-rbindlist(c(lapply(base_sets,function(z)rbindlist(lapply(z$results,`[[`,"pairs"))),lapply(pp,`[[`,"pairs")),fill=TRUE)
globals[,p_holm:=p.adjust(p_raw,"holm"),by=analysis];pairs[,p_holm:=p.adjust(p_raw,"holm"),by=.(analysis,outcome)]
refs<-pairs[is_reference_contrast==TRUE];support<-rbindlist(c(lapply(base_sets,`[[`,"support"),lapply(pp,`[[`,"support")),fill=TRUE)
fwrite(globals,file.path(tabdir,"tableS_gmm_dxa_global_tests.csv"));fwrite(means,file.path(tabdir,"tableS_gmm_dxa_adjusted_means.csv"));fwrite(pairs,file.path(tabdir,"tableS_gmm_dxa_pairwise_differences.csv"));fwrite(refs,file.path(tabdir,"tableS_gmm_dxa_reference_contrasts.csv"));fwrite(support,file.path(qc,"stage11_gmm_dxa_support_diagnostics.csv"))
saveRDS(list(modal=modal$models,uncertain=uncertain$models,soft=soft$models,pseudo=pp,pseudo_draws=draws),file.path(out,"gmm_dxa_secondary_models.rds"),compress="xz")
paths<-c(models=file.path(out,"gmm_dxa_secondary_models.rds"),global=file.path(tabdir,"tableS_gmm_dxa_global_tests.csv"),means=file.path(tabdir,"tableS_gmm_dxa_adjusted_means.csv"),pairs=file.path(tabdir,"tableS_gmm_dxa_pairwise_differences.csv"),refs=file.path(tabdir,"tableS_gmm_dxa_reference_contrasts.csv"),support=file.path(qc,"stage11_gmm_dxa_support_diagnostics.csv"))
manifest<-list(status="PASS_PENDING_INDEPENDENT_VALIDATION",generated_at=format(Sys.time(),"%Y-%m-%dT%H:%M:%S%z"),continuous_fpc_remains_primary=TRUE,original_frozen_assignments_used=TRUE,reference_profile_id=2L,pseudo_class_draws=B,formula_covariates=cv$primary_formula,output_sha256=as.list(setNames(vapply(paths,sha256_file,character(1)),names(paths))))
write_yaml(manifest,file.path(qc,"stage11_gmm_dxa_manifest.yml"));cat("GMM_DXA_SECONDARY_MODELS_PASS\n")
