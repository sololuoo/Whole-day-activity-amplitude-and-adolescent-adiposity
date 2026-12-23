args<-commandArgs(TRUE);stopifnot(length(args)>=3)
suppressPackageStartupMessages({library(data.table);library(jsonlite)})
core<-args[1];person<-args[2];out<-args[3]
f<-as.data.frame(readRDS(file.path(core,'data_derived/stage6_covariates_mi/mec_stage6_encoded_frame.rds')))
s<-as.data.frame(fread(person));key<-function(d)paste(d$cycle,d$SEQN)
stopifnot(!anyDuplicated(key(f)),!anyDuplicated(key(s)),nrow(f)==19151,nrow(s)==1830)
ix<-match(key(f),key(s));f$TAIL_SHARE30_raw<-s$TAIL_SHARE30_raw[ix];f$mean_wake<-s$mean_wake[ix]
stopifnot(sum(is.finite(f$TAIL_SHARE30_raw))==1810)
audit<-list(status='PASS',full_n=nrow(f),exposure_n=nrow(s),share_finite_n=sum(is.finite(f$TAIL_SHARE30_raw)),definition='original kernel and frozen valid-day definition',no_outcome_fit=TRUE)
if(length(args)>=4){
 old<-readRDS(args[4]);j<-match(key(f),key(old));stopifnot(!anyNA(j))
 stopifnot(identical(is.finite(f$TAIL_SHARE30_raw),is.finite(old$TAIL_SHARE30_raw[j])))
 ok<-is.finite(f$TAIL_SHARE30_raw);delta<-max(abs(f$TAIL_SHARE30_raw[ok]-old$TAIL_SHARE30_raw[j][ok]));stopifnot(delta<=1e-10)
 exposure<-f$exposure_eligible%in%TRUE;stopifnot(max(abs(f$mean_wake[exposure]-old$mean_wake[j][exposure]))<=1e-10)
 audit$frozen_share_max_abs_difference<-delta;audit$frozen_validity_identical<-TRUE
}
saveRDS(f,out);write_json(audit,paste0(out,'.aggregate_validation.json'),auto_unbox=TRUE,pretty=TRUE)
cat('SHARE30_FRAME_PASS; participant output retained remotely\n')
