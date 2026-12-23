#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[[1]] else ".", mustWork = TRUE)
suppressPackageStartupMessages({library(data.table); library(survey); library(yaml)})
options(survey.lonely.psu = "adjust", warn = 1)
source(file.path(root, "scripts", "stage4_utils.R"))

gate <- system2("Rscript", c(file.path(root, "scripts", "19_verify_exposure_freeze.R"), root), stdout=TRUE, stderr=TRUE)
if (!any(grepl("EXPOSURE_FREEZE_GATE_PASS", gate, fixed=TRUE))) stop("Frozen exposure hash guard failed")
contract_path <- file.path(root, "config", "stage13_weekday_weekend_metrics_contract.yml")
ct <- read_yaml(contract_path)
out <- file.path(root, ct$outputs$derived_directory); res <- file.path(root, ct$outputs$directory)
dir.create(out, recursive=TRUE, showWarnings=FALSE); dir.create(res, recursive=TRUE, showWarnings=FALSE)

ref <- readRDS(file.path(root, ct$inputs$frozen_fpca))
curve_gz <- file.path(out, "paired_overall_weekday_weekend_curves.csv.gz")
cur <- fread(cmd=sprintf("gzip -dc %s", shQuote(curve_gz)))
daily <- fread(file.path(out, "daily_rhythm_metrics.csv"))
profiles <- fread(file.path(root, ct$inputs$frozen_gmm))
full <- as.data.table(readRDS(file.path(root, "data_derived/mec_full_frame.rds")))
if (any(grepl("^DX|DXX|BMX|fat|trunk|obesity|waist", names(full), ignore.case=TRUE))) stop("Outcome-blind input gate failed")

key <- ref$meta[, c("cycle","SEQN")]
if (anyDuplicated(key) || anyDuplicated(cur[, .(cycle,SEQN)])) stop("Duplicate participant keys")
setkey(cur, cycle, SEQN); setkey(profiles, cycle, SEQN)
paired_idx <- match(paste(key$cycle,key$SEQN), paste(cur$cycle,cur$SEQN))
paired <- !is.na(paired_idx)
if (sum(paired) < ct$acceptance_gates$paired_sample_minimum) stop("Paired sample below contract gate")

extract_matrix <- function(prefix) {
  cols <- sprintf("%s_bin_%03d", prefix, 0:287)
  as.matrix(cur[paired_idx[paired], ..cols])
}
Ywd <- extract_matrix("weekday"); Ywe <- extract_matrix("weekend")
Yov <- ref$Y[paired,,drop=FALSE]
design <- fourier_design(288L, 9L, 24)
smooth0 <- function(Y) { fit <- Y %*% design$Q %*% t(design$Q); list(fitted=fit, coords=fit %*% design$Q) }
swd <- smooth0(Ywd); swe <- smooth0(Ywe)
fwd0 <- fit_fpca(swd$coords, design$Q, ncomp=4L); fwe0 <- fit_fpca(swe$coords, design$Q, ncomp=4L)
awd <- align_components(ref$main$loadings, fwd0$loadings, fwd0$scores)
awe <- align_components(ref$main$loadings, fwe0$loadings, fwe0$scores)

wcor <- function(x,y,w) {
  ok <- is.finite(x)&is.finite(y)&is.finite(w)&w>0; x<-x[ok];y<-y[ok];w<-w[ok]/sum(w[ok])
  mx<-sum(w*x);my<-sum(w*y);sum(w*(x-mx)*(y-my))/sqrt(sum(w*(x-mx)^2)*sum(w*(y-my)^2))
}
frozen_scores <- ref$main$scores[paired,,drop=FALSE]; ww <- ref$meta$WTMEC4YR[paired]
stab <- rbindlist(lapply(list(weekday=list(a=awd, fit=fwd0), weekend=list(a=awe,fit=fwe0)), function(z) {
  period <- if (identical(z$a, awd)) "weekday" else "weekend"
  data.table(period=period, component=paste0("fPC",1:4),
             component_label=colnames(ref$main$loadings), loading_correlation=z$a$correlations,
             score_correlation_unweighted=diag(cor(frozen_scores,z$a$scores)),
             score_correlation_weighted=vapply(1:4, function(j) wcor(frozen_scores[,j],z$a$scores[,j],ww), numeric(1)),
             variance_explained=z$fit$variance[z$a$assignment],
             maximum_subspace_angle_degrees=max(subspace_angles(ref$main$loadings,z$a$loadings)))
}))
fwrite(stab, file.path(res,"weekday_weekend_fpca_stability.csv"))

fscale <- weighted_mean_sd(ref$main$scores, ref$meta$WTMEC4YR)
project_frozen <- function(fit) {
  raw <- sweep(fit,2L,ref$main$mean_curve,"-") %*% ref$main$loadings
  sweep(sweep(raw,2L,fscale$mean,"-"),2L,fscale$sd,"/")
}
pwd <- project_frozen(swd$fitted); pwe <- project_frozen(swe$fitted)
projection <- data.table(cycle=key$cycle[paired],SEQN=key$SEQN[paired])
for(j in 1:4) {
  projection[[paste0("weekday_fpc_svy_z",j)]] <- pwd[,j]
  projection[[paste0("weekend_fpc_svy_z",j)]] <- pwe[,j]
  projection[[paste0("weekend_minus_weekday_fpc_z",j)]] <- pwe[,j]-pwd[,j]
}
fwrite(projection,file.path(out,"weekday_weekend_frozen_fpc_projections.csv"))

curve_metrics <- function(Y,prefix) {
  template <- circular_window_metrics(unname(as.numeric(Y[1L,])))
  z <- t(vapply(seq_len(nrow(Y)), function(i) circular_window_metrics(unname(as.numeric(Y[i,]))), numeric(length(template))))
  colnames(z) <- names(template)
  m <- as.data.table(z)
  if(!identical(names(m),names(template))) stop("Curve metric naming failure")
  setnames(m,names(m),paste0(prefix,"_",names(m)));m
}
metrics <- cbind(data.table(cycle=key$cycle,SEQN=key$SEQN), ref$metrics[, setdiff(names(ref$metrics),c("cycle","SEQN","RIAGENDR","RIDEXAGM","WTMEC4YR","extreme_curve_metric")), with=FALSE])
setnames(metrics,setdiff(names(metrics),c("cycle","SEQN")),paste0("overall_",setdiff(names(metrics),c("cycle","SEQN"))))
subm <- cbind(data.table(cycle=key$cycle[paired],SEQN=key$SEQN[paired]),curve_metrics(Ywd,"weekday"),curve_metrics(Ywe,"weekend"))
metrics <- merge(metrics,subm,by=c("cycle","SEQN"),all.x=TRUE,sort=FALSE)
dwide <- dcast(daily,cycle+SEQN~period,value.var=c("intradaily_variability","interdaily_stability"))
old_daily_names <- setdiff(names(dwide),c("cycle","SEQN"))
new_daily_names <- sub("^(.*)_(overall|weekday|weekend)$","\\2_\\1",old_daily_names)
if(any(old_daily_names==new_daily_names)||anyDuplicated(new_daily_names)) stop("Daily IV/IS period-prefix renaming failed")
setnames(dwide, old=old_daily_names, new=new_daily_names)
metrics <- merge(metrics,dwide,by=c("cycle","SEQN"),all.x=TRUE,sort=FALSE)
for(v in c("mean_mims","sd_mims","max_mims","M10_mean","L5_mean","relative_amplitude","roughness","intradaily_variability","interdaily_stability")) {
  a<-paste0("weekday_",v);b<-paste0("weekend_",v)
  if(all(c(a,b)%in%names(metrics))) {
    if(length(metrics[[a]])!=nrow(metrics)||length(metrics[[b]])!=nrow(metrics)) stop("Invalid metric columns: ",a,", ",b)
    metrics[[paste0("delta_",v)]]<-metrics[[b]]-metrics[[a]]
  }
}
circ_diff <- function(a,b) ((b-a+12)%%24)-12
for(v in c("peak_time_h","M10_start_h","L5_start_h","circular_centroid_h")) {
  a<-paste0("weekday_",v);b<-paste0("weekend_",v)
  if(!all(c(a,b)%in%names(metrics))) stop("Missing timing columns: ",a,", ",b,"; available=",paste(grep("weekday|weekend",names(metrics),value=TRUE),collapse=","))
  metrics[[paste0("delta_",v)]]<-circ_diff(metrics[[a]],metrics[[b]])
}
metrics <- merge(metrics,as.data.table(ref$scores)[,.(cycle,SEQN,fpc_svy_z1,fpc_svy_z2,fpc_svy_z3,fpc_svy_z4)],by=c("cycle","SEQN"),all.x=TRUE,sort=FALSE)
metrics <- merge(metrics,profiles[,.(cycle,SEQN,profile_id,profile_label)],by=c("cycle","SEQN"),all.x=TRUE,sort=FALSE)
saveRDS(metrics,file.path(out,"traditional_rhythm_metrics_and_scores.rds"))
fwrite(metrics,file.path(out,"traditional_rhythm_metrics_and_scores.csv"))

base <- full[,.(cycle,SEQN,SDMVSTRA,SDMVPSU,WTMEC4YR)]
dat <- merge(base,metrics,by=c("cycle","SEQN"),all.x=TRUE,sort=FALSE)
dat[,exposure_domain:=!is.na(fpc_svy_z1)]
des <- svydesign(ids=~SDMVPSU,strata=~SDMVSTRA,weights=~WTMEC4YR,nest=TRUE,data=as.data.frame(dat))

timing <- grep("(peak_time_h|M10_start_h|L5_start_h|circular_centroid_h)$",names(metrics),value=TRUE)
timing <- setdiff(timing,grep("^delta_",timing,value=TRUE))
candidate <- setdiff(names(metrics),c("cycle","SEQN","profile_id","profile_label",paste0("fpc_svy_z",1:4)))
candidate <- candidate[!grepl("^overall_(RIAGENDR|RIDEXAGM|WTMEC4YR)$",candidate)]
candidate <- candidate[vapply(metrics[,..candidate],is.numeric,logical(1))]

circ_mean <- function(x,w){a<-2*pi*x/24; (atan2(sum(w*sin(a)),sum(w*cos(a)))%%(2*pi))*24/(2*pi)}
results <- list(); audit <- list(); ri<-0L; ai<-0L
for(v in candidate) {
  ok <- dat$exposure_domain & is.finite(dat[[v]])
  if(sum(ok)<100) next
  dd <- subset(des,ok)
  is_time <- v %in% timing
  is_delta_time <- grepl("^delta_.*(time_h|start_h|centroid_h)$",v)
  if(is_time) {
    ii<-which(ok);w<-dat$WTMEC4YR[ii];mu<-circ_mean(dat[[v]][ii],w)
    dat[[paste0(v,"__model")]]<-((dat[[v]]-mu+12)%%24)-12
    edge<-sum(w[abs(dat[[paste0(v,"__model")]][ii])>=11])/sum(w)
  } else if(is_delta_time) {
    dat[[paste0(v,"__model")]]<-dat[[v]]
    ii<-which(ok);w<-dat$WTMEC4YR[ii];mu<-0;edge<-sum(w[abs(dat[[v]][ii])>=11])/sum(w)
  } else {dat[[paste0(v,"__model")]]<-dat[[v]];mu<-NA_real_;edge<-NA_real_}
  ai<-ai+1L;audit[[ai]]<-data.table(metric=v,n=sum(ok),timing=is_time||is_delta_time,circular_center_h=mu,weighted_cut_edge_fraction=edge,gate_pass=!is.finite(edge)||edge<=0.02)
  if(is.finite(edge)&&edge>0.02) next
  dat[,metric_domain__:=exposure_domain & is.finite(get(v)) & is.finite(get(paste0(v,"__model")))]
  des2 <- svydesign(ids=~SDMVPSU,strata=~SDMVSTRA,weights=~WTMEC4YR,nest=TRUE,data=as.data.frame(dat))
  dd <- subset(des2,metric_domain__)
  mv<-paste0(v,"__model");mf<-as.formula(paste0("~",mv))
  sm<-as.numeric(coef(svymean(mf,dd)));ss<-sqrt(as.numeric(svyvar(mf,dd)))
  if(!is.finite(ss)||ss<=0) next
  form<-as.formula(sprintf("I((%s - %.17g)/%.17g) ~ fpc_svy_z1+fpc_svy_z2+fpc_svy_z3+fpc_svy_z4",paste0(v,"__model"),sm,ss))
  mod<-svyglm(form,design=dd)
  co<-coef(mod)[paste0("fpc_svy_z",1:4)];se<-sqrt(diag(vcov(mod)))[paste0("fpc_svy_z",1:4)];df<-mod$df.residual
  ri<-ri+1L;results[[ri]]<-data.table(metric=v,metric_type=if(is_time||is_delta_time)"timing_hours" else "continuous",n=nrow(dd$variables),component=paste0("fPC",1:4),estimate_metric_sd=co,se_metric_sd=se,lower_95=co+qt(.025,df)*se,upper_95=co+qt(.975,df)*se,p_raw=2*pt(abs(co/se),df,lower.tail=FALSE),metric_mean_model_scale=sm,metric_sd_model_scale=ss,estimate_original_units=co*ss,df=df)
}
assoc<-rbindlist(results,fill=TRUE);assoc[,p_fdr_bh:=p.adjust(p_raw,method="BH")]
fwrite(assoc,file.path(res,"fpc_traditional_metric_survey_associations.csv"))
fwrite(rbindlist(audit,fill=TRUE),file.path(res,"timing_metric_discontinuity_audit.csv"))

# Survey-weighted paired mean curves and differences, preserving the full MEC design before domain subsetting.
curve_dat <- merge(base,cur,by=c("cycle","SEQN"),all.x=TRUE,sort=FALSE)
curve_dat[,paired_domain:=!is.na(weekday_bin_000)&!is.na(weekend_bin_000)]
for(j in 0:287) curve_dat[[sprintf("delta_bin_%03d",j)]]<-curve_dat[[sprintf("weekend_bin_%03d",j)]]-curve_dat[[sprintf("weekday_bin_%03d",j)]]
cdes<-svydesign(ids=~SDMVPSU,strata=~SDMVSTRA,weights=~WTMEC4YR,nest=TRUE,data=as.data.frame(curve_dat));cd<-subset(cdes,paired_domain)
curve_out<-rbindlist(lapply(c("weekday","weekend","delta"),function(p){
  vv<-sprintf("%s_bin_%03d",p,0:287);m<-svymean(as.formula(paste("~",paste(vv,collapse="+"))),cd,na.rm=TRUE)
  data.table(period=p,bin5=0:287,time_h=(0:287)/12,estimate=as.numeric(coef(m)),se=as.numeric(SE(m)),lower_95=as.numeric(coef(m))-qt(.975,degf(cd))*as.numeric(SE(m)),upper_95=as.numeric(coef(m))+qt(.975,degf(cd))*as.numeric(SE(m)))
}))
fwrite(curve_out,file.path(res,"survey_weighted_weekday_weekend_curves.csv"))

# GMM profiles are described only with exposure-derived metrics; no health outcome is read or tested.
core<-c("overall_mean_mims","overall_M10_mean","overall_L5_mean","overall_relative_amplitude","overall_intradaily_variability","overall_interdaily_stability")
profile_desc<-rbindlist(lapply(core,function(v){
  rbindlist(lapply(sort(unique(na.omit(metrics$profile_id))),function(k){
    dk<-subset(des,exposure_domain & profile_id==k);m<-svymean(as.formula(paste0("~",v)),dk,na.rm=TRUE)
    data.table(metric=v,profile_id=k,n=sum(is.finite(dk$variables[[v]])),estimate=as.numeric(coef(m)),se=as.numeric(SE(m)))
  }))
}))
fwrite(profile_desc,file.path(res,"gmm_profile_traditional_metrics_descriptive.csv"))
saveRDS(list(stability=stab,weekday_fit=fwd0,weekend_fit=fwe0,weekday_aligned=awd,weekend_aligned=awe,associations=assoc,curve_summary=curve_out),file.path(out,"stage13_models.rds"))
cat("STAGE13_MODEL_FIT_PASS paired=",sum(paired)," associations=",nrow(assoc),"\n",sep="")
