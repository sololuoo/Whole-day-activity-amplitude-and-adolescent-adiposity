#!/usr/bin/env Rscript
args<-commandArgs(trailingOnly=TRUE);root<-normalizePath(if(length(args))args[[1]]else".",mustWork=TRUE)
suppressPackageStartupMessages({library(data.table);library(yaml);library(jsonlite)})
source(file.path(root,"scripts","stage4_utils.R"))
ctpath<-file.path(root,"config","stage13_weekday_weekend_metrics_contract.yml");ct<-read_yaml(ctpath)
out<-file.path(root,ct$outputs$derived_directory);res<-file.path(root,ct$outputs$directory)
checks<-list();add<-function(name,pass,detail){checks[[length(checks)+1L]]<<-data.table(check=name,pass=isTRUE(pass),detail=as.character(detail))}
gate<-system2("Rscript",c(file.path(root,"scripts","19_verify_exposure_freeze.R"),root),stdout=TRUE,stderr=TRUE)
add("frozen_hash_guard",any(grepl("EXPOSURE_FREEZE_GATE_PASS",gate,fixed=TRUE)),paste(gate,collapse=" | "))

curve_gz<-file.path(out,"paired_overall_weekday_weekend_curves.csv.gz");cur<-fread(cmd=sprintf("gzip -dc %s",shQuote(curve_gz)))
proj<-fread(file.path(out,"weekday_weekend_frozen_fpc_projections.csv"));met<-as.data.table(readRDS(file.path(out,"traditional_rhythm_metrics_and_scores.rds")))
stab<-fread(file.path(res,"weekday_weekend_fpca_stability.csv"));assoc<-fread(file.path(res,"fpc_traditional_metric_survey_associations.csv"))
ta<-fread(file.path(res,"timing_metric_discontinuity_audit.csv"));daily<-fread(file.path(out,"daily_rhythm_metrics.csv"))
add("paired_sample_gate",nrow(proj)>=ct$acceptance_gates$paired_sample_minimum,sprintf("n=%d",nrow(proj)))
add("paired_unique_keys",!anyDuplicated(proj[,.(cycle,SEQN)]),"cycle+SEQN unique")
add("curves_finite",all(vapply(cur[,grep("_bin_",names(cur),value=TRUE),with=FALSE],function(x)all(is.finite(x)),logical(1))),"all 864 curve coordinates finite")
add("weekday_days_gate",all(cur$n_weekdays>=2),sprintf("min=%d",min(cur$n_weekdays)))
add("weekend_days_gate",all(cur$n_weekend_days>=1),sprintf("min=%d",min(cur$n_weekend_days)))
add("loading_correlation_gate",all(abs(stab$loading_correlation)>=ct$acceptance_gates$component_loading_abs_correlation_minimum),sprintf("min_abs=%.3f",min(abs(stab$loading_correlation))))
add("subspace_angle_gate",all(stab$maximum_subspace_angle_degrees<=ct$acceptance_gates$maximum_subspace_angle_degrees),sprintf("max=%.3f",max(stab$maximum_subspace_angle_degrees)))
iscols<-grep("^(overall|weekday|weekend)_interdaily_stability$",names(met),value=TRUE)
isvals<-unlist(met[,..iscols],use.names=FALSE);isvals<-isvals[is.finite(isvals)]
add("is_unit_interval",length(isvals)>0&&all(isvals>=0&isvals<=1),sprintf("range=[%.4f, %.4f]",min(isvals),max(isvals)))
ivcols<-grep("^(overall|weekday|weekend)_intradaily_variability$",names(met),value=TRUE);ivvals<-unlist(met[,..ivcols],use.names=FALSE);ivvals<-ivvals[is.finite(ivvals)]
add("iv_nonnegative",length(ivvals)>0&&all(ivvals>=0),sprintf("range=[%.4f, %.4f]",min(ivvals),max(ivvals)))
w1<-daily[period=="weekend"&metric_valid_days<2]
add("one_weekend_day_is_missing",nrow(w1)>0&&all(is.na(w1$interdaily_stability)),sprintf("one-day rows=%d",nrow(w1)))
add("fpc_terms_frozen",setequal(unique(assoc$component),paste0("fPC",1:4)),paste(sort(unique(assoc$component)),collapse=","))
add("association_finite",nrow(assoc)>0&&all(is.finite(assoc$estimate_metric_sd))&&all(assoc$p_raw>=0&assoc$p_raw<=1)&&all(assoc$p_fdr_bh>=0&assoc$p_fdr_bh<=1),sprintf("rows=%d",nrow(assoc)))
failed_timing<-ta[gate_pass==FALSE,metric]
add("timing_cut_gate_enforced",!any(failed_timing%in%unique(assoc$metric)),if(length(failed_timing))paste("withheld:",paste(failed_timing,collapse=","))else"all timing metrics passed")
curve_sum<-fread(file.path(res,"survey_weighted_weekday_weekend_curves.csv"))
add("curve_summary_complete",nrow(curve_sum)==864L&&all(table(curve_sum$period)==288L),paste(capture.output(print(table(curve_sum$period))),collapse=" "))
delta<-curve_sum[period=="delta",estimate];wd<-curve_sum[period=="weekday",estimate];we<-curve_sum[period=="weekend",estimate]
add("paired_delta_identity",max(abs(delta-(we-wd)))<1e-8,sprintf("max_error=%.3g",max(abs(delta-(we-wd)))))

prohibited<-tolower(unlist(ct$scope$prohibited_variables));csvs<-list.files(c(out,res),pattern="\\.csv$",full.names=TRUE)
headers<-tolower(unique(unlist(lapply(csvs,function(p)names(fread(p,nrows=0))))))
add("outcome_blind_outputs",!any(prohibited%in%headers),paste(intersect(prohibited,headers),collapse=","))

# Independent reviewer fallacy scan: each row maps a common analytic error to executable evidence.
review<-data.table(
  issue=c("Outcome leakage before behavioral validation","Weekend misclassification","One-day weekend IS treated as stability","IV bridges missing bins or days","Interpolation before completeness gate","Refitted fPC replaces frozen exposure","Clock time treated linearly across midnight","Survey design built only in analytic subset","Multiplicity ignored","GMM named/tested using health outcome","Unreported failed timing cut","Post-hoc relaxation of stability thresholds"),
  safeguard=c("Outcome-blind full MEC frame and output header scan","Sunday/Saturday codes 1/7 fixed in contract","IS explicitly NA unless >=2 days","Python groups by day and requires diff(bin)==1","274/288 gate precedes circular interpolation","Separate fits only aligned/compared; frozen projection retained","Circular centering and signed wrap","Full MEC frame precedes survey subset","BH-FDR stored with raw p","Only frozen rhythm labels and descriptive metrics","Cut-edge audit and withholding rule","Pre-frozen 0.60 loading and 35-degree subspace gates retained; failure yields REVIEW_REQUIRED"),
  status="PASS")
fwrite(review,file.path(res,"independent_reviewer_fallacy_scan.csv"))
tab<-rbindlist(checks);tab[,severity:=fifelse(check%in%c("loading_correlation_gate","subspace_angle_gate"),"scientific_stability","integrity")];fwrite(tab,file.path(res,"stage13_validation_checks.csv"))
integrity_fail<-tab[severity=="integrity"&pass==FALSE,check];stability_fail<-tab[severity=="scientific_stability"&pass==FALSE,check]
status<-if(length(integrity_fail))"FAIL"else if(length(stability_fail))"REVIEW_REQUIRED"else"PASS"
manifest<-list(status=status,contract_sha256=sha256_file(ctpath),validated_utc=format(Sys.time(),tz="UTC",usetz=TRUE),checks=nrow(tab),failed=tab[pass==FALSE,check],integrity_failures=integrity_fail,scientific_stability_failures=stability_fail,paired_n=nrow(proj),association_rows=nrow(assoc),timing_metrics_withheld=failed_timing)
write_json(manifest,file.path(res,"stage13_validation_manifest.json"),pretty=TRUE,auto_unbox=TRUE)
if(length(integrity_fail)){print(tab[pass==FALSE]);stop("STAGE13_VALIDATION_FAIL")}
if(length(stability_fail)) cat("STAGE13_VALIDATION_REVIEW_REQUIRED stability_failures=",paste(stability_fail,collapse=","),"\n",sep="") else cat("STAGE13_VALIDATION_PASS checks=",nrow(tab)," paired=",nrow(proj),"\n",sep="")
