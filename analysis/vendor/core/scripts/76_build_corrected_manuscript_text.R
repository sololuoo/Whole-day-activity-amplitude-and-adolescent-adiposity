#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[[1L]] else ".", mustWork = TRUE)
suppressPackageStartupMessages({library(data.table); library(yaml)})

contract <- read_yaml(file.path(root, "config", "supplementary_submission_contract_v3_ridreth3.yml"))
out <- file.path(root, contract$manuscript_output_root)
dir.create(out, recursive = TRUE, showWarnings = FALSE)

coef <- fread(file.path(root, "results", "tables", "table2_primary_fpca_models.csv"))
joint <- fread(file.path(root, "results", "tables", "table2_primary_fpca_joint_tests.csv"))
sex_joint <- fread(file.path(root, "results", "tables", "sex_interaction_joint_tests.csv"))
selection <- fread(file.path(root, "results", "qc", "stage8_selection_models", "stage8_primary_vs_selection_weighted.csv"))
domain <- yaml::read_yaml(file.path(root, "results", "qc", "stage5_domains", "stage5_validation_summary.json"))

primary <- coef[analysis == "complete_case_primary"]
if (nrow(primary) != 8L || nrow(joint[analysis == "complete_case_primary"]) != 2L) stop("Primary result rows incomplete")
if (!all(primary$residual_df == 9L)) stop("Corrected primary models must have residual design df 9")

fmt <- function(x, digits = 3L) sprintf(paste0("%.", digits, "f"), x)
fmtp <- function(x) ifelse(x < .001, "<0.001", sprintf("%.3f", x))
row_for <- function(target_outcome) primary[outcome == target_outcome & term == "fpc_svy_z1"]
t <- row_for("total_fat"); r <- row_for("trunk_fat")
jt <- joint[analysis == "complete_case_primary" & outcome == "total_fat"]
jr <- joint[analysis == "complete_case_primary" & outcome == "trunk_fat"]
max_selection_change <- max(selection$absolute_change, na.rm = TRUE)

abstract <- c(
  "# Corrected abstract and Results integration draft",
  "",
  "## Abstract",
  "",
  paste0("We characterized outcome-blind 24-hour wrist-accelerometer trajectories in 1,830 adolescents aged 144–239 months from NHANES 2011–2014 and related continuous functional principal-component (fPC) scores to dual-energy X-ray absorptiometry adiposity using the complex survey design. Models used the prespecified six-category RIDRETH3 race and ethnicity variable. The first four fPCs explained 82.7% of trajectory variation. In complete-case analyses, a 1-SD higher raw-MIMS fPC1, which primarily represented greater overall daily activity amplitude, was associated with ", fmt(t$estimate), " percentage points lower total body fat (95% CI ", fmt(t$lower_95), " to ", fmt(t$upper_95), "; BH-FDR P=", fmtp(t$p_fdr_bh), ") and ", fmt(r$estimate), " percentage points lower trunk fat (95% CI ", fmt(r$lower_95), " to ", fmt(r$upper_95), "; BH-FDR P=", fmtp(r$p_fdr_bh), "). Four-fPC joint tests remained supported for total and trunk fat (Holm P=", fmtp(jt$p_holm), " and ", fmtp(jr$p_holm), ", respectively). Multiple imputation and selection-weighted estimates were directionally concordant, with a maximum selection-weighted coefficient change of ", fmt(max_selection_change), " percentage points. Gaussian-mixture profiles were retained only for visualization and interpretation because bootstrap stability had a broad lower tail. These cross-sectional associations do not establish temporality or causality and apply to adolescents represented by the valid-accelerometer and outcome-specific DXA domains."),
  "",
  "## Results",
  "",
  "### Outcome-blind 24-hour activity representation",
  "",
  "The full MEC frame included 19,151 participants; 2,636 met the examination-age definition of 144–239 months, and 1,830 contributed at least four valid accelerometer days and an eligible 288-bin trajectory. Table 1 uses six-category RIDRETH3 and reports Non-Hispanic Asian separately from Other or multiracial participants (Fig. 1; Supplementary Tables S1–S2). The first four outcome-blind fPCs explained 82.7% of trajectory variation (Supplementary Table S4). fPC1 primarily represented overall activity amplitude on the raw-MIMS scale. The Gaussian-mixture profiles in Fig. 2 were used only for visualization and interpretation; their broad bootstrap ARI lower tail precluded treating them as stable natural subtypes (Supplementary Table S5; Supplementary Fig. S3).",
  "",
  "### Continuous fPC associations with DXA adiposity",
  "",
  paste0("The total-fat domain included ", jt$n_domain, " participants and ", jt$n_model, " complete cases; the trunk-fat domain included ", jr$n_domain, " participants and ", jr$n_model, " complete cases. After adjustment for the frozen covariate set, including six-category RIDRETH3, a 1-SD higher fPC1 was associated with lower total fat (", fmt(t$estimate), " percentage points; 95% CI ", fmt(t$lower_95), " to ", fmt(t$upper_95), ") and lower trunk fat (", fmt(r$estimate), " percentage points; 95% CI ", fmt(r$lower_95), " to ", fmt(r$upper_95), "). Component-level BH-FDR P values were ", fmtp(t$p_fdr_bh), " and ", fmtp(r$p_fdr_bh), ", respectively (Table 2; Fig. 3). Four-fPC joint tests used denominator design df=9 and remained supported after Holm correction (", fmtp(jt$p_holm), " and ", fmtp(jr$p_holm), ")."),
  "",
  "### Missingness, selection and heterogeneity",
  "",
  paste0("Forty-imputation estimates and selection-weighted estimates preserved the directions of all eight primary component–outcome coefficients. The largest absolute change under selection weighting was ", fmt(max_selection_change), " percentage points (Supplementary Tables S3 and S7; Supplementary Fig. S5). Sex-interaction tests did not provide clear evidence of heterogeneity (Supplementary Table S6; Supplementary Fig. S4); absence of statistical evidence was not interpreted as equivalence."),
  "",
  "### Sensitivity and secondary analyses",
  "",
  "Alternative accelerometer definitions, functional forms, cycle checks, influence analyses and covariate encodings are reported in Supplementary Table S7 and Supplementary Fig. S5. The raw-MIMS and log1p representations target different scales; therefore, the component-specific fPC1 result is described as raw-MIMS-scale evidence rather than a scale-invariant rhythm effect. BMI-for-age z score, waist-to-height ratio and obesity analyses remained secondary to DXA outcomes (Supplementary Table S8; Supplementary Figs. S1, S2 and S7). Weekday–weekend analyses failed the prespecified loading-correlation and subspace-angle stability gates, retained REVIEW_REQUIRED status and withheld delta_peak_time_h (Supplementary Fig. S6).",
  "",
  "### Interpretation boundary",
  "",
  "The analysis is cross-sectional. Survey weighting addresses the NHANES sample design, while domain and selection analyses cannot remove bias from unmeasured accelerometer or DXA availability mechanisms. The results therefore describe adjusted associations in the represented valid-accelerometer and outcome-specific DXA populations, without establishing temporality or causality."
)
writeLines(abstract, file.path(out, "abstract_results_crossrefs_draft.md"), useBytes = TRUE)

allocation <- c(
  "# Corrected result allocation and cross-references",
  "",
  "- Table 1 contains survey-weighted exposure-cohort characteristics and explicitly separates Non-Hispanic Asian from Other or multiracial participants under RIDRETH3.",
  "- Table 2 and Figure 3 contain the corrected continuous-fPC primary estimates and design degrees of freedom.",
  "- Figure 1 contains the outcome-blind cohort and fPCA construction.",
  "- Figure 2 is a secondary visualization and interpretation layer for GMM profiles.",
  "- Supplementary Tables S1–S8 contain provenance, flow, selection, fPCA/GMM stability, interactions, sensitivities and secondary outcomes.",
  "- Supplementary Figures S1–S7 contain outcome-domain/distribution, secondary-outcome, GMM uncertainty, sex heterogeneity, sensitivity, weekday–weekend stability and nonlinear-curve evidence, respectively.",
  "- All inferential wording is cross-sectional and avoids causal or unconditional representativeness claims."
)
writeLines(allocation, file.path(out, "result_allocation_and_crossrefs.md"), useBytes = TRUE)

ledger <- c(
  "# Corrected terminology ledger",
  "",
  "- Population: adolescents aged 144–239 months at the MEC examination.",
  "- Race and ethnicity: six-category RIDRETH3; Non-Hispanic White reference; Non-Hispanic Asian is a separate category.",
  "- Primary exposure: continuous fPC1–fPC4 scores from outcome-blind raw-MIMS trajectories.",
  "- fPC1 wording: overall daily activity amplitude on the raw-MIMS scale.",
  "- GMM wording: data-driven profiles with classification uncertainty; visualization and interpretation only.",
  "- Effect wording: percentage-point difference in DXA fat percentage per 1 survey-weighted SD of an fPC score.",
  "- Causal boundary: cross-sectional association; without establishing temporality or causality.",
  "- External-validity boundary: represented valid-accelerometer and outcome-specific DXA domains, not all adolescents unconditionally."
)
writeLines(ledger, file.path(out, "terminology_ledger.md"), useBytes = TRUE)
cat("CORRECTED_MANUSCRIPT_TEXT_RIDRETH3_PASS\n")
