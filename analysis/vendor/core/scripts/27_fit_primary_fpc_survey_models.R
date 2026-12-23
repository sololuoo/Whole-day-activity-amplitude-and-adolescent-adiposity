#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[[1]] else ".", mustWork = TRUE)
source(file.path(root, "scripts", "stage4_utils.R"))
source(file.path(root, "scripts", "covariate_utils.R"))
options(stringsAsFactors = FALSE, warn = 1, survey.lonely.psu = "adjust")
suppressPackageStartupMessages({library(data.table); library(yaml); library(survey); library(splines); library(jsonlite)})
gate <- system2("Rscript", c(file.path(root,"scripts","25_verify_stage6_covariate_mi_freeze.R"),root), stdout=TRUE,stderr=TRUE)
if (!any(grepl("STAGE6_COVARIATE_MI_FREEZE_GATE_PASS",gate,fixed=TRUE))) stop("Stage 6 covariate/MI freeze gate failed")

out <- file.path(root,"data_derived","stage7_primary_models")
tabdir <- file.path(root,"results","tables")
qc <- file.path(root,"results","qc","stage7_primary_models")
dir.create(out,recursive=TRUE,showWarnings=FALSE); dir.create(tabdir,recursive=TRUE,showWarnings=FALSE); dir.create(qc,recursive=TRUE,showWarnings=FALSE)
ct <- read_yaml(file.path(root,"config","stage6_covariate_mi_contract_2026-08-27.yml"))
f <- as.data.table(readRDS(file.path(root,"data_derived","stage6_covariates_mi","mec_stage6_encoded_frame.rds")))
mi_objs <- list(total_fat=readRDS(file.path(root,"data_derived","stage6_covariates_mi","mi_total_fat.rds")),
                trunk_fat=readRDS(file.path(root,"data_derived","stage6_covariates_mi","mi_trunk_fat.rds")))
knots <- as.numeric(unlist(ct$encoding$age$knots)); bounds <- as.numeric(unlist(ct$encoding$age$boundary_knots))
fpc_terms <- paste0("fpc_svy_z",1:4)

encode_refs <- function(d) {
  d$sex_f <- relevel(factor(d$sex_f, levels=c("Male","Female")), ref="Male")
  d$race_f <- normalize_ridreth3_factor(d$race_f, "primary-model race_f")
  d$household_education_f <- relevel(factor(d$household_education_f, levels=c("Less than 9th grade","9th-11th grade","High school/GED","Some college/AA","College graduate or above")), ref="High school/GED")
  d$season_f <- relevel(factor(d$season_f,levels=c("Nov-Apr","May-Oct")),ref="Nov-Apr")
  d$cycle_f <- relevel(factor(d$cycle_f,levels=c("2011-2012","2013-2014")),ref="2011-2012")
  d
}
make_formula <- function(y) as.formula(sprintf(
  "%s ~ %s + ns(age_years_exam, knots=c(%s), Boundary.knots=c(%s))*sex_f + race_f + INDFMPIR + household_education_f + season_f + cycle_f",
  y,paste(fpc_terms,collapse=" + "),paste(format(knots,digits=16),collapse=","),paste(format(bounds,digits=16),collapse=",")))
make_design <- function(dat) svydesign(ids=~SDMVPSU,strata=~SDMVSTRA,weights=~WTMEC4YR,nest=TRUE,data=encode_refs(as.data.frame(dat)))

wald_joint <- function(model, terms=fpc_terms) {
  b <- coef(model)[terms]; V <- vcov(model)[terms,terms,drop=FALSE]; k <- length(terms)
  Fv <- as.numeric(crossprod(b,solve(V,b))/k); ddf <- model$df.residual
  data.table(statistic=Fv,numerator_df=k,denominator_df=ddf,p_raw=pf(Fv,k,ddf,lower.tail=FALSE))
}
coef_table <- function(model,outcome,analysis,n_domain,n_model,m=NA_integer_) {
  s <- summary(model)$coefficients
  z <- data.table(term=fpc_terms,estimate=s[fpc_terms,1],se=s[fpc_terms,2],p_raw=s[fpc_terms,4])
  z[,`:=`(lower_95=estimate+qt(.025,df=model$df.residual)*se,upper_95=estimate+qt(.975,df=model$df.residual)*se,
           outcome=outcome,analysis=analysis,n_domain=n_domain,n_model=n_model,design_df=32L,residual_df=model$df.residual,m=m)]
  setcolorder(z,c("analysis","outcome","term","estimate","se","lower_95","upper_95","p_raw","n_domain","n_model","design_df","residual_df","m")); z
}

full_design <- make_design(f)
stopifnot(nrow(full_design$variables)==19151L,degf(full_design)==32L)
specs <- list(total_fat=list(y="DXDTOPF",domain="domain_total_fat",cc="domain_total_fat_cc"),
              trunk_fat=list(y="DXDTRPF",domain="domain_trunk_fat",cc="domain_trunk_fat_cc"))
cc_models <- list(); cc_coef <- list(); cc_joint <- list(); diagnostics <- list()
for (nm in names(specs)) {
  sp <- specs[[nm]]; des <- full_design[full_design$variables[[sp$cc]] %in% TRUE, ]; form <- make_formula(sp$y)
  mod <- svyglm(form,design=des,family=gaussian())
  if (mod$df.residual <= 0) stop("Non-positive residual design df: ",nm)
  mm <- model.matrix(mod); if (qr(mm)$rank != ncol(mm)) stop("Rank-deficient primary model: ",nm)
  cc_models[[nm]] <- mod
  cc_coef[[nm]] <- coef_table(mod,nm,"complete_case_primary",sum(f[[sp$domain]]),nrow(des$variables))
  jt <- wald_joint(mod); jt[,`:=`(analysis="complete_case_primary",outcome=nm,n_domain=sum(f[[sp$domain]]),n_model=nrow(des$variables))]
  cc_joint[[nm]] <- jt
  w <- weights(des,type="sampling"); res <- residuals(mod,type="response"); fit <- fitted(mod)
  hv <- tryCatch(hatvalues(mod),error=function(e) rep(NA_real_,length(res)))
  db <- tryCatch(dfbeta(mod)[,fpc_terms,drop=FALSE],error=function(e) matrix(NA_real_,nrow=length(res),ncol=4))
  X <- mm[,colnames(mm)!="(Intercept)",drop=FALSE]
  wn <- w/sum(w); xmean <- colSums(wn*X); Xc <- sweep(X,2,xmean,"-")
  xsd <- sqrt(colSums(wn*Xc^2)); keep <- is.finite(xsd)&xsd>1e-10
  Xz <- sweep(Xc[,keep,drop=FALSE],2,xsd[keep],"/")
  scaled_condition <- kappa(sqrt(wn)*Xz,exact=TRUE)
  fpc_vif <- vapply(fpc_terms,function(v){
    yv <- X[,v]; Z <- cbind(1,X[,setdiff(colnames(X),v),drop=FALSE]); sw <- sqrt(w)
    fitv <- lm.fit(sw*Z,sw*yv); pred <- as.numeric(Z%*%fitv$coefficients)
    r2 <- 1-sum(w*(yv-pred)^2)/sum(w*(yv-weighted.mean(yv,w))^2)
    1/(1-r2)
  },numeric(1))
  diagnostics[[nm]] <- data.table(outcome=nm,n=nrow(des$variables),design_df=degf(des),residual_df=mod$df.residual,
    model_columns=ncol(mm),model_rank=qr(mm)$rank,kish_effective_n=(sum(w)^2/sum(w^2)),
    weight_min=min(w),weight_median=median(w),weight_p99=quantile(w,.99),weight_max=max(w),max_weight_share=max(w)/sum(w),
    residual_mean=mean(res),weighted_residual_mean=weighted.mean(res,w),residual_sd=sd(res),max_abs_standardized_residual=max(abs(scale(res))),
    pearson_abs_residual_fitted=cor(abs(res),fit,method="pearson"),spearman_abs_residual_fitted=cor(abs(res),fit,method="spearman"),
    max_hat=max(hv,na.rm=TRUE),max_abs_fpc_dfbeta=max(abs(db),na.rm=TRUE),extreme_fpc_any_n=sum(rowSums(abs(des$variables[,fpc_terms])>4)>0),
    weighted_scaled_design_condition_number=scaled_condition,
    fpc1_weighted_vif=fpc_vif[1],fpc2_weighted_vif=fpc_vif[2],fpc3_weighted_vif=fpc_vif[3],fpc4_weighted_vif=fpc_vif[4],max_fpc_weighted_vif=max(fpc_vif))
}
saveRDS(cc_models,file.path(out,"primary_complete_case_models.rds"),compress="xz")

rubin_pool <- function(models, outcome) {
  Q <- do.call(rbind,lapply(models,coef)); U <- lapply(models,vcov); p <- ncol(Q); m <- nrow(Q)
  qbar <- colMeans(Q); ubar <- Reduce("+",U)/m; B <- stats::cov(Q); Tm <- ubar+(1+1/m)*B
  v0 <- min(vapply(models,function(x)x$df.residual,numeric(1)))
  within <- diag(ubar); between <- diag(B); r <- (1+1/m)*between/within
  vold <- ifelse(r>0,(m-1)*(1+1/r)^2,Inf)
  lambda <- ifelse(is.finite(vold),(r+2/(vold+3))/(r+1),0)
  vobs <- ((v0+1)/(v0+3))*v0*(1-lambda)
  df <- ifelse(is.finite(vold),vold*vobs/(vold+vobs),v0)
  se <- sqrt(diag(Tm)); pv <- 2*pt(abs(qbar/se),df=df,lower.tail=FALSE)
  coef_out <- data.table(term=names(qbar),estimate=qbar,se=se,lower_95=qbar+qt(.025,df)*se,upper_95=qbar+qt(.975,df)*se,p_raw=pv,mi_df=df,missing_information=lambda)
  ix <- match(fpc_terms,names(qbar)); b <- qbar[ix]; Ut <- ubar[ix,ix,drop=FALSE]; Bt <- B[ix,ix,drop=FALSE]; Tt <- Tm[ix,ix,drop=FALSE]; k <- length(ix)
  rj <- (1+1/m)*sum(diag(solve(Ut,Bt)))/k
  voldj <- if (rj>0) (m-1)*(1+1/rj)^2 else Inf
  lambdaj <- if (is.finite(voldj)) (rj+2/(voldj+3))/(rj+1) else 0
  vobsj <- ((v0+1)/(v0+3))*v0*(1-lambdaj)
  dfj <- if (is.finite(voldj)) voldj*vobsj/(voldj+vobsj) else v0
  Fv <- as.numeric(crossprod(b,solve(Tt,b))/k)
  joint <- data.table(statistic=Fv,numerator_df=k,denominator_df=dfj,p_raw=pf(Fv,k,dfj,lower.tail=FALSE),average_relative_increase=rj,missing_information=lambdaj)
  list(coef=coef_out,joint=joint,qbar=qbar,T=Tm)
}

mi_coef <- list(); mi_joint <- list(); mi_pooled <- list()
for (nm in names(specs)) {
  sp <- specs[[nm]]; obj <- mi_objs[[nm]]; idx <- obj$completed[[1]]$full_row_index; models <- vector("list",length(obj$completed))
  for (i in seq_along(obj$completed)) {
    d <- copy(f); z <- obj$completed[[i]]
    if (!identical(idx,z$full_row_index)) stop("MI row order changed: ",nm," imputation ",i)
    d[idx,INDFMPIR:=z$INDFMPIR]
    d[idx,household_education:=z$household_education]
    d[idx,household_education_f:=factor(z$household_education,levels=1:5,labels=c("Less than 9th grade","9th-11th grade","High school/GED","Some college/AA","College graduate or above"))]
    des_all <- make_design(d); des <- des_all[des_all$variables[[sp$domain]] %in% TRUE, ]
    models[[i]] <- svyglm(make_formula(sp$y),design=des,family=gaussian())
    if (models[[i]]$df.residual<=0) stop("Non-positive MI residual df")
  }
  pool <- rubin_pool(models,nm); mi_pooled[[nm]] <- pool
  z <- pool$coef[term %in% fpc_terms]
  z[,`:=`(analysis="multiple_imputation_sensitivity",outcome=nm,n_domain=sum(f[[sp$domain]]),n_model=sum(f[[sp$domain]]),design_df=32L,residual_df=min(vapply(models,function(x)x$df.residual,numeric(1))),m=length(models))]
  setcolorder(z,c("analysis","outcome","term","estimate","se","lower_95","upper_95","p_raw","mi_df","missing_information","n_domain","n_model","design_df","residual_df","m")); mi_coef[[nm]] <- z
  jt <- pool$joint; jt[,`:=`(analysis="multiple_imputation_sensitivity",outcome=nm,n_domain=sum(f[[sp$domain]]),n_model=sum(f[[sp$domain]]),m=length(models))]; mi_joint[[nm]] <- jt
}
saveRDS(mi_pooled,file.path(out,"primary_mi_pooled_results.rds"),compress="xz")

coefs <- rbindlist(c(cc_coef,mi_coef),fill=TRUE)
coefs[,p_fdr_bh:=p.adjust(p_raw,method="BH"),by=analysis]
joints <- rbindlist(c(cc_joint,mi_joint),fill=TRUE)
joints[,p_holm:=p.adjust(p_raw,method="holm"),by=analysis]
fwrite(coefs,file.path(tabdir,"table2_primary_fpca_models.csv"))
fwrite(joints,file.path(tabdir,"table2_primary_fpca_joint_tests.csv"))
fwrite(rbindlist(diagnostics,fill=TRUE),file.path(qc,"stage7_primary_model_diagnostics.csv"))

outputs <- c(cc_models=file.path(out,"primary_complete_case_models.rds"),mi_pooled=file.path(out,"primary_mi_pooled_results.rds"),
             coefficients=file.path(tabdir,"table2_primary_fpca_models.csv"),joint_tests=file.path(tabdir,"table2_primary_fpca_joint_tests.csv"),
             diagnostics=file.path(qc,"stage7_primary_model_diagnostics.csv"))
manifest <- list(status="PASS_PENDING_INDEPENDENT_VALIDATION",generated_at=format(Sys.time(),"%Y-%m-%dT%H:%M:%S%z"),
  exposure_freeze_gate="PASS",stage5_domain_gate="PASS",stage6_covariate_mi_gate="PASS",gmm_models_fitted=FALSE,
  primary_analysis="complete_case survey-weighted Gaussian regression",mi_role="missing-data sensitivity",
  formula=ct$primary_formula,multiplicity=ct$multiplicity,
  output_sha256=as.list(setNames(vapply(outputs,sha256_file,character(1)),names(outputs))))
write_yaml(manifest,file.path(qc,"stage7_primary_model_manifest.yml"))
cat("STAGE7_PRIMARY_FPC_MODELS_PASS\n")
