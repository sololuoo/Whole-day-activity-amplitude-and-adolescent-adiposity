#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly=TRUE); root <- normalizePath(if(length(args))args[[1]]else".",mustWork=TRUE)
source(file.path(root,"scripts","stage14_utils.R")); gate <- stage14_gate(root); source(file.path(root,"scripts","stage4_utils.R"))
suppressPackageStartupMessages(library(mice))
f <- as.data.table(readRDS(file.path(root,"data_derived","stage14_secondary_outcomes","mec_stage14_secondary_outcomes.rds")))
out <- file.path(root,"data_derived","stage14_secondary_outcomes"); qc <- file.path(root,"results","qc","stage14_secondary_outcomes")
f[, `:=`(log_WTMEC4YR=log(WTMEC4YR), strata_f=factor(SDMVSTRA), psu_code_f=factor(SDMVPSU))]

make_mi <- function(domain, outcome, seed) {
  idx <- which(f[[domain]] %in% TRUE)
  z <- data.frame(full_row_index=idx, INDFMPIR=f$INDFMPIR[idx],
    household_education_f=ordered(f$household_education[idx],levels=1:5),
    BMXBMI=f$BMXBMI[idx], BMXWAIST=f$BMXWAIST[idx], outcome=f[[outcome]][idx],
    age_years_exam=f$age_years_exam[idx], sex_f=f$sex_f[idx], race_f=f$race_f[idx],
    season_f=f$season_f[idx], cycle_f=f$cycle_f[idx], log_WTMEC4YR=f$log_WTMEC4YR[idx],
    strata_f=f$strata_f[idx], psu_code_f=f$psu_code_f[idx],
    fpc_svy_z1=f$fpc_svy_z1[idx],fpc_svy_z2=f$fpc_svy_z2[idx],
    fpc_svy_z3=f$fpc_svy_z3[idx],fpc_svy_z4=f$fpc_svy_z4[idx])
  method <- rep("",ncol(z)); names(method)<-names(z)
  method["INDFMPIR"] <- "pmm"; method["household_education_f"] <- "polr"
  pred <- matrix(0L,ncol(z),ncol(z),dimnames=list(names(z),names(z)))
  targets <- names(method)[method!=""]; pred[targets,setdiff(names(z),c("full_row_index",targets))] <- 1L
  pred["INDFMPIR","household_education_f"]<-1L; pred["household_education_f","INDFMPIR"]<-1L
  # Cycle is exactly encoded by the cycle-specific NHANES strata. Retain cycle
  # in every outcome model, but omit it from the MICE predictor matrix to avoid
  # deterministic collinearity and repeated predictor-removal events.
  pred[,"cycle_f"] <- 0L
  where <- is.na(z); where[,method==""]<-FALSE
  set.seed(seed)
  imp <- mice(z,m=40,maxit=20,method=method,predictorMatrix=pred,where=where,donors=5,
              seed=seed,printFlag=FALSE,polr.to.loggedEvents=TRUE)
  completed <- lapply(seq_len(imp$m),function(i){zz<-complete(imp,i); data.frame(full_row_index=zz$full_row_index,
    INDFMPIR=zz$INDFMPIR,household_education=as.integer(zz$household_education_f))})
  list(domain=domain,outcome=outcome,seed=seed,mids=imp,completed=completed)
}
mi_bmi <- make_mi("domain_bmiz","bmi_z_cdc2000",2026082401L)
mi_whtr <- make_mi("domain_whtr","whtr",2026082402L)
saveRDS(mi_bmi,file.path(out,"mi_bmi_shared.rds"),compress="xz")
saveRDS(mi_whtr,file.path(out,"mi_whtr.rds"),compress="xz")

missing <- rbindlist(lapply(c(bmiz="domain_bmiz",whtr="domain_whtr",obesity="domain_obesity"),function(dom){
  z<-f[get(dom)==TRUE]; rbindlist(lapply(c("INDFMPIR","household_education"),function(v)data.table(variable=v,n=.N,missing_n=sum(is.na(z[[v]])),missing_pct=100*mean(is.na(z[[v]])))))
}),idcol="outcome")
fwrite(missing,file.path(qc,"secondary_covariate_missingness.csv"))

chain <- function(obj,label){a<-obj$mids$chainMean;if(is.null(a))return(data.table()); vars<-intersect(c("INDFMPIR","household_education_f"),dimnames(a)[[1]])
  rbindlist(lapply(vars,function(v){x<-a[v,,,drop=FALSE][1,,];if(is.null(dim(x)))x<-matrix(x,ncol=obj$mids$m);use<-seq.int(max(1,nrow(x)-9),nrow(x));
    slopes<-apply(x[use,,drop=FALSE],2,function(y)coef(lm(y~seq_along(y)))[2]);sc<-sd(as.numeric(x[use,,drop=FALSE]),na.rm=TRUE)
    data.table(outcome=label,variable=v,max_abs_tail_slope=max(abs(slopes),na.rm=TRUE),slope_over_tail_sd=ifelse(is.finite(sc)&sc>0,max(abs(slopes),na.rm=TRUE)/sc,0))}))}
fwrite(rbindlist(list(chain(mi_bmi,"bmi_shared"),chain(mi_whtr,"whtr"))),file.path(qc,"secondary_mi_chain_qc.csv"))
events <- rbindlist(lapply(list(bmi_shared=mi_bmi$mids,whtr=mi_whtr$mids),function(x)if(is.null(x$loggedEvents))data.table()else as.data.table(x$loggedEvents)),idcol="domain",fill=TRUE)
events_path <- file.path(qc,"secondary_mi_logged_events.csv")
if (ncol(events)==0L) writeLines(character(),events_path) else fwrite(events,events_path)
files<-c(mi_bmi=file.path(out,"mi_bmi_shared.rds"),mi_whtr=file.path(out,"mi_whtr.rds"))
write_yaml(list(status="PASS",m=40,maxit=20,outcomes_imputed=FALSE,cycle_omitted_from_mice_predictors_due_exact_strata_encoding=TRUE,contract_sha256=gate$contract_sha256,
 output_sha256=as.list(setNames(vapply(files,sha256_file,character(1)),names(files)))),file.path(qc,"mi_manifest.yml"))
cat("STAGE14_SECONDARY_MI_PASS\n")
