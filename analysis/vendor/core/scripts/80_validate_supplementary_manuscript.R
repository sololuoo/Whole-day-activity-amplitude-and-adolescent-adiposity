#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly=TRUE)
root <- normalizePath(if(length(args)) args[[1]] else ".",mustWork=TRUE)
suppressPackageStartupMessages({library(data.table);library(yaml);library(jsonlite)})
source(file.path(root,"scripts","stage4_utils.R"));source(file.path(root,"scripts","stage5_gmm_utils.R"))
contract <- read_yaml(file.path(root,"config","supplementary_submission_contract_v3_ridreth3.yml"))
mapping <- fread(file.path(root,contract$mapping_file))
mapping <- mapping[!role %in% unlist(contract$excluded_mapping_roles)]
stopifnot(setequal(unique(mapping$supplement),paste0("S",1:8)),!anyDuplicated(mapping$destination))
if(any(!file.exists(file.path(root,mapping$source)))) stop("SUPPLEMENTARY_SOURCE_MISSING")
run_freeze_guard(root)
audit <- fromJSON(file.path(root,"results/qc/stage5_gmm_stability_v2/stage5_gmm_enhanced_audit_summary.json"))
stopifnot(identical(audit$status,"PASS"),isTRUE(audit$continuous_fpc_remains_primary),
          identical(audit$gmm_role,contract$main_evidence_chain$gmm_role),isTRUE(audit$original_freeze_unchanged))

expected <- unlist(contract$expected_documents)
if(any(!file.exists(file.path(root,expected)))) stop("EXPECTED_DOCUMENT_MISSING: ",paste(expected[!file.exists(file.path(root,expected))],collapse=", "))
dest_path <- function(d) file.path(root,contract$output_root,d)
copied <- vapply(mapping$destination,dest_path,character(1))
if(any(!file.exists(copied))) stop("SUPPLEMENTARY_COPY_MISSING")
source_hash <- vapply(file.path(root,mapping$source),sha256_file,character(1))
copy_hash <- vapply(copied,sha256_file,character(1))
stopifnot(identical(unname(source_hash),unname(copy_hash)))

manifest <- fread(file.path(root,contract$output_root,"supplementary_file_manifest.csv"))
stopifnot(nrow(manifest)==nrow(mapping),identical(unname(manifest$sha256),unname(source_hash)))
stopifnot(all(table(mapping$supplement)>0),sum(mapping$supplement=="S5" & mapping$role=="secondary_analysis")==4L)
figure_manifest <- fread(file.path(root,contract$figure_result_root,"supplementary_figure_manifest.csv"))
stopifnot(nrow(figure_manifest)==28L,setequal(unique(figure_manifest$figure),paste0("S",1:7)))
figure_files <- file.path(root,contract$figure_output_root,paste0(figure_manifest$stem,".",figure_manifest$format))
stopifnot(all(file.exists(figure_files)),identical(unname(vapply(figure_files,sha256_file,character(1))),unname(figure_manifest$sha256)))
science <- fromJSON(file.path(root,contract$figure_result_root,"qa","scientific_validation.json"))
effective <- fromJSON(file.path(root,contract$figure_result_root,"qa","effective_export_audit.json"))
stopifnot(identical(science$status,"PASS"),identical(effective$status,"PASS"),effective$font_floor_pt>=7)

draft <- paste(readLines(file.path(root,contract$manuscript_output_root,"abstract_results_crossrefs_draft.md"),warn=FALSE),collapse="\n")
for(ref in c("Table 1","Table 2","Fig. 1","Fig. 2","Fig. 3","Supplementary Tables S1–S2","Supplementary Table S4","Supplementary Table S5","Supplementary Tables S3 and S7","Supplementary Table S6","Supplementary Table S7","Supplementary Table S8","Supplementary Fig. S3","Supplementary Fig. S4","Supplementary Fig. S5","Supplementary Fig. S6","Supplementary Figs. S1, S2 and S7")) {
  if(!grepl(ref,draft,fixed=TRUE)) stop("CROSS_REFERENCE_MISSING: ",ref)
}
if(grepl("caused|causally|causal effect|improved adiposity|healthy profile",draft,ignore.case=TRUE)) stop("UNBOUNDED_CAUSAL_OR_PROFILE_LANGUAGE")
if(!grepl("cross-sectional",draft,ignore.case=TRUE)) stop("CROSS_SECTIONAL_BOUNDARY_MISSING")
if(!grepl("without establishing temporality or causality",draft,ignore.case=TRUE)) stop("CAUSAL_BOUNDARY_MISSING")
if(!grepl("visualization and interpretation",draft,ignore.case=TRUE)) stop("GMM_ROLE_DISCLOSURE_MISSING")

qa_dir <- file.path(root,"results/qc/submission_integration/supplementary_v3_ridreth3");dir.create(qa_dir,recursive=TRUE,showWarnings=FALSE)
report <- list(status="PASS",supplementary_tables=paste0("S",1:8),files_copied=nrow(mapping),hash_identity="PASS",
               main_chain=list(tables=c("Table 1","Table 2"),figures=c("Figure 1","Figure 2","Figure 3")),
               supplementary_figures=paste0("S",1:7),font_floor_pt=7,
               gmm_dxa="Supplementary Table S5 and Supplementary Figure S3",stage14_forest="Supplementary Figure S2",
               manuscript_text="integration draft generated because no pre-existing manuscript file was present",
               validated_at_utc=format(Sys.time(),tz="UTC",usetz=TRUE))
write_json(report,file.path(qa_dir,"supplementary_manuscript_validation.json"),auto_unbox=TRUE,pretty=TRUE)
cat("SUPPLEMENTARY_MANUSCRIPT_VALIDATION_PASS\n")
