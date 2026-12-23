#!/usr/bin/env Rscript
args<-commandArgs(trailingOnly=TRUE);root<-normalizePath(if(length(args))args[[1]]else".",mustWork=TRUE)
source(file.path(root,"scripts","stage4_utils.R"));suppressPackageStartupMessages(library(yaml))
qc<-file.path(root,"results","qc","stage8_selection_weights");m<-read_yaml(file.path(qc,"stage8_selection_weight_manifest.yml"))
if(!identical(m$status,"PASS")||!identical(m$weighted_outcome_models_fitted,FALSE))stop("Stage 8 selection-weight manifest not frozen pre-outcome")
ct<-file.path(root,"config","stage8_selection_weight_contract_2026-08-27.yml");if(!identical(sha256_file(ct),m$contract_sha256))stop("Selection contract hash mismatch")
paths<-c(mi=file.path(root,"data_derived","stage8_selection_weights","selection_predictor_mi.rds"),weights=file.path(root,"data_derived","stage8_selection_weights","selection_weights.rds"))
obs<-vapply(paths,sha256_file,character(1));exp<-unlist(m$output_sha256,use.names=TRUE)[names(paths)]
if(!identical(unname(obs),unname(exp)))stop("Selection-weight derived hash mismatch")
val<-file.path(qc,"stage8_selection_weight_independent_validation.csv");if(!file.exists(val)||!identical(sha256_file(val),m$independent_validation_sha256))stop("Selection-weight validation hash mismatch")
cat("STAGE8_SELECTION_WEIGHT_FREEZE_GATE_PASS\n")
