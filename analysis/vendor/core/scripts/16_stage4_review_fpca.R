#!/usr/bin/env Rscript
args<-commandArgs(trailingOnly=TRUE);root<-normalizePath(if(length(args))args[[1]] else ".",mustWork=TRUE)
library(data.table);q<-file.path(root,"results","qc","stage4")
cat("VARIANCE\n");print(fread(file.path(q,"fpca_variance_direction.csv")))
cat("SENSITIVITY\n");print(fread(file.path(q,"fpca_sensitivity_stability.csv")))
x<-fread(file.path(q,"fpca_psu_bootstrap.csv"));cat("BOOTSTRAP\n")
print(x[,.(median_r=median(loading_cor),q025=quantile(loading_cor,.025),min_r=min(loading_cor),
 median_angle=median(max_subspace_angle_deg),q975_angle=quantile(max_subspace_angle_deg,.975)),by=component])
