#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly=TRUE)
root <- normalizePath(if(length(args)) args[[1]] else ".",mustWork=TRUE)
suppressPackageStartupMessages({library(data.table);library(yaml);library(jsonlite)})
source(file.path(root,"scripts","stage4_utils.R"));source(file.path(root,"scripts","stage5_gmm_utils.R"))
contract <- read_yaml(file.path(root,"config","supplementary_submission_contract_v3_ridreth3.yml"))
stage13_gate_contract <- read_yaml(file.path(root,"config","stage13_weekday_weekend_metrics_contract.yml"))
loading_gate <- as.numeric(stage13_gate_contract$acceptance_gates$component_loading_abs_correlation_minimum)
if(length(loading_gate) != 1L || !is.finite(loading_gate)) stop("Invalid Stage 13 loading-correlation gate")
mapping <- fread(file.path(root,contract$mapping_file))
mapping <- mapping[!role %in% unlist(contract$excluded_mapping_roles)]
run_freeze_guard(root)
audit <- fromJSON(file.path(root,"results/qc/stage5_gmm_stability_v2/stage5_gmm_enhanced_audit_summary.json"))
if(!identical(audit$status,"PASS") || !isTRUE(audit$continuous_fpc_remains_primary) ||
   !identical(audit$gmm_role,contract$main_evidence_chain$gmm_role) || !isTRUE(audit$original_freeze_unchanged)) stop("Frozen GMM role guard failed")

out_root <- file.path(root,contract$output_root)
fig_root <- file.path(root,contract$figure_output_root)
dir.create(out_root,recursive=TRUE,showWarnings=FALSE);dir.create(fig_root,recursive=TRUE,showWarnings=FALSE)
dest_path <- function(d) file.path(out_root,d)

rows <- vector("list",nrow(mapping))
for(i in seq_len(nrow(mapping))){
  src <- file.path(root,mapping$source[i]); dst <- dest_path(mapping$destination[i])
  if(!file.exists(src)) stop("Source missing: ",mapping$source[i])
  dir.create(dirname(dst),recursive=TRUE,showWarnings=FALSE)
  src_hash <- sha256_file(src)
  if(file.exists(dst)){
    if(!identical(sha256_file(dst),src_hash)) stop("Refusing to overwrite non-identical versioned output: ",dst)
  } else if(!file.copy(src,dst,overwrite=FALSE,copy.mode=TRUE,copy.date=TRUE)) stop("Copy failed: ",src)
  rows[[i]] <- data.table(supplement=mapping$supplement[i],title=mapping$title[i],role=mapping$role[i],
    source=mapping$source[i],delivery=file.path(contract$output_root,mapping$destination[i]),
    sha256=src_hash,bytes=file.info(src)$size)
}
manifest <- rbindlist(rows)
fwrite(manifest,file.path(out_root,"supplementary_file_manifest.csv"))

captions <- c(
  "# Supplementary Tables S1–S8 | submission index",
  "",
  "This index implements the prespecified supplementary-table contract. Each directory contains frozen, validated source tables copied without numerical transformation; `supplementary_file_manifest.csv` records source paths, roles, byte sizes and SHA-256 hashes.",
  "",
  "## Supplementary Table S1 | Files, variables, coding and derivation rules",
  "Variable dictionary, domain manifest and frozen semantic profile-label contract. This table documents provenance and coding; it does not contain outcome inference.",
  "",
  "## Supplementary Table S2 | Sample inclusion flow and exclusion reasons",
  "Accelerometer eligibility, DXA-domain flow, primary-domain exclusion reasons and secondary-outcome availability. Counts are unweighted unless a weighted population column is explicitly shown.",
  "",
  "## Supplementary Table S3 | Weighted comparison of outcome-included and outcome-missing participants",
  "Survey-weighted standardized mean differences and DXA selection summaries used to assess outcome-availability selection.",
  "",
  "## Supplementary Table S4 | fPCA variance, direction and stability",
  "Variance explained, semantic direction mapping, sensitivity concordance and stratified-PSU bootstrap results for the frozen outcome-blind fPCA solution.",
  "",
  "## Supplementary Table S5 | GMM candidate audit, stability and secondary DXA translation",
  "All-candidate GMM gate results and bootstrap summaries, followed by the former main Table 3 components (global tests, adjusted means and contrasts). The GMM-DXA analysis is secondary; continuous fPC scores remain the primary exposures.",
  "",
  "## Supplementary Table S6 | Sex heterogeneity models",
  "Joint interaction tests, component-level interaction estimates and sex-specific marginal slopes. Non-significant interaction tests are not interpreted as proof of identical effects.",
  "",
  "## Supplementary Table S7 | Sensitivity analyses for primary continuous-fPC models",
  "Selection weighting, nonlinear and flexible specifications, logit outcome transformations, alternative covariate coding, cycle checks, influence/age checks and accelerometer-processing sensitivities.",
  "",
  "## Supplementary Table S8 | Secondary anthropometric outcomes",
  "BMI-for-age z score, waist-to-height ratio and obesity analyses, including joint tests, component estimates, interaction/nonlinearity checks, selection-weighted and influence diagnostics. These outcomes are secondary to DXA total and trunk fat percentage.",
  "",
  "Supplementary Figures use their own S1–S7 numbering and are indexed in `Supplementary_Figure_Legends_S1-S7.md`."
)
index_path <- file.path(out_root,"Supplementary_Tables_S1-S8_index.md")
if(file.exists(index_path)){
  if(!identical(readLines(index_path,warn=FALSE),captions)) stop("Refusing to overwrite non-identical supplementary index")
} else writeLines(captions,index_path,useBytes=TRUE)

figure_result_root <- file.path(root,contract$figure_result_root)
figure_manifest <- fread(file.path(figure_result_root,"supplementary_figure_manifest.csv"))
if(!setequal(unique(figure_manifest$figure),paste0("S",1:7)) || nrow(figure_manifest)!=28L) stop("Supplementary Figure S1-S7 manifest incomplete")
science <- fromJSON(file.path(figure_result_root,"qa","scientific_validation.json"))
effective <- fromJSON(file.path(figure_result_root,"qa","effective_export_audit.json"))
if(!identical(science$status,"PASS") || !identical(effective$status,"PASS") || effective$font_floor_pt < 7) stop("Supplementary figure QA gate failed")
legends <- c(
  "# Supplementary Figure Legends S1–S7",
  "",
  "## Supplementary Figure S1 | Outcome domains, availability and distributions",
  "a, Unweighted participant flow from the full MEC frame to the frozen valid-accelerometer exposure cohort and outcome-specific secondary domains. b, Survey-weighted outcome availability with unweighted counts. c, Survey-weighted BMI-z and waist-to-height-ratio distributions; the nrd0 bandwidth is estimated without weights and survey weights are applied to density contributions. d, Survey-weighted obesity prevalence by sex with 95% confidence intervals. Counts are unweighted unless explicitly labelled weighted.",
  "",
  "## Supplementary Figure S2 | Secondary adiposity outcome associations",
  "Survey-weighted complete-case associations per 1-SD higher frozen fPC score, with all four fPCs entered jointly. Points are estimates and bars are 95% confidence intervals. Reference values are 0 for BMI-z and WHtR differences and 1 for obesity prevalence ratios. Outcome-specific analytic n is shown in each facet. Component P values are controlled by BH-FDR across the 12 secondary outcome–fPC coefficients.",
  "",
  "## Supplementary Figure S3 | GMM–DXA secondary analysis and classification uncertainty",
  "a, Adjusted differences in total and trunk fat percentage relative to the intermediate-amplitude profile under modal, posterior-thresholded, posterior-probability and pseudo-class analyses. b, Global P values Holm-adjusted across the two DXA outcomes within each analysis; the dashed line denotes 0.05. c, Full adjusted Rand-index distribution from 200 successful stratified-PSU bootstrap replicates for the selected 3-VVE solution; the dashed red line denotes the 0.70 gate and the solid line the median. GMM analyses are secondary and classification-uncertain.",
  "",
  "## Supplementary Figure S4 | Sex heterogeneity",
  "a,b, Descriptive sex-specific estimates for primary DXA and secondary adiposity outcomes. c, Prespecified four-degree-of-freedom joint fPC-by-sex interaction tests. Primary-DXA interaction P values are Holm-adjusted across two outcomes; secondary-outcome interaction P values are BH-adjusted across three outcomes. Heterogeneity inference rests on the joint tests rather than visual subgroup differences.",
  "",
  "## Supplementary Figure S5 | Primary and secondary sensitivity diagnostics",
  "a, Primary fPC1 estimates across the prespecified complete-case, imputation, accelerometer-processing, transform/smoothing, covariate, influence/age and selection-weighting scenarios. b, Exact multiplicity-adjusted four-fPC joint P values for the same scenarios. c, Secondary-outcome signed estimate/SE matrix without significance-based selection. d, Kish effective sample size before and after selection weighting.",
  "",
  "## Supplementary Figure S6 | Weekday–weekend stability and Stage 13 gates",
  sprintf("a,b, Survey-weighted weekday, weekend and paired difference curves. c, Loading and survey-weighted score correlations with the prespecified %.2f gate. d, Maximum subspace angles with the 35-degree gate. e, Compact decision table showing the prespecified criteria, observed values and gate status. Loading-correlation and subspace-angle gates failed; overall status remains REVIEW_REQUIRED and delta_peak_time_h is withheld.", loading_gate),
  "",
  "## Supplementary Figure S7 | Exploratory nonlinear adjusted curves for secondary outcomes",
  "Survey-weighted marginal predictions from prespecified one-fPC-at-a-time 3-df natural-spline models across the weighted 2.5th–97.5th percentile of each frozen fPC score. Shading denotes 95% confidence intervals; panel annotations report BH-FDR-adjusted two-df nonlinear-component P values across the 12 secondary outcome–fPC tests. These curves are exploratory."
)
legend_path <- file.path(figure_result_root,"Supplementary_Figure_Legends_S1-S7.md")
if(file.exists(legend_path)){
  if(!identical(readLines(legend_path,warn=FALSE),legends)) stop("Refusing to overwrite non-identical supplementary figure legends")
} else writeLines(legends,legend_path,useBytes=TRUE)
cat("SUPPLEMENTARY_S1_S8_ASSEMBLY_PASS\n")
