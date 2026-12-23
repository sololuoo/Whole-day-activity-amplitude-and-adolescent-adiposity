#!/usr/bin/env Rscript
args<-commandArgs(trailingOnly=TRUE);root<-normalizePath(if(length(args))args[[1]] else ".",mustWork=TRUE)
library(data.table);q<-file.path(root,"results","qc","stage4")
cat("BEST\n");print(fread(file.path(q,"gmm_best_by_class_count.csv")))
cat("PROFILES\n");print(fread(file.path(q,"gmm_profile_summary_unlabeled.csv")))
x<-fread(file.path(q,"gmm_psu_bootstrap.csv"));cat("BOOT\n");print(x[success==TRUE,.(n=.N,median_ari=median(ari),q025=quantile(ari,.025),q975=quantile(ari,.975),min_ari=min(ari)),by=G])
