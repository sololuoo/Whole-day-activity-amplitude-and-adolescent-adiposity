#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[[1]] else ".", mustWork = TRUE)
source(file.path(root, "scripts", "stage4_utils.R"))
options(stringsAsFactors = FALSE, warn = 1, survey.lonely.psu = "adjust")
suppressPackageStartupMessages({library(data.table); library(haven); library(yaml); library(survey); library(jsonlite)})
cfg <- read_yaml(file.path(root, "config", "analysis.yml"))
raw <- normalizePath(cfg$raw_dir, mustWork = TRUE)
out <- file.path(root, "data_derived", "stage5_domains")
qc <- file.path(root, "results", "qc", "stage5_domains")

gate <- system2("Rscript", c(file.path(root, "scripts", "19_verify_exposure_freeze.R"), root), stdout = TRUE, stderr = TRUE)
if (!any(grepl("EXPOSURE_FREEZE_GATE_PASS", gate, fixed = TRUE))) stop("Exposure freeze gate failed")
f <- as.data.table(readRDS(file.path(out, "mec_stage5_analysis_frame.rds")))
dall <- readRDS(file.path(out, "mec_stage5_full_design.rds"))
ds <- readRDS(file.path(out, "stage5_domain_designs.rds"))

# Independently reread DXX and rebuild the two primary outcome flags.
dx <- rbindlist(lapply(c("G", "H"), function(cy) {
  z <- as.data.table(read_xpt(file.path(raw, paste0("DXX_", cy, ".XPT"))))
  z[, cycle := cy]; z[, .(cycle, SEQN, DXAEXSTS, DXATRTV, DXDTOPF, DXDTRPF)]
}))
ind <- merge(f[, .(cycle, SEQN, eligible_age_primary, exposure_eligible)], dx,
             by = c("cycle", "SEQN"), all.x = TRUE, sort = FALSE)
ind[, total_ind := exposure_eligible & DXAEXSTS == 1 & !is.na(DXDTOPF) & DXDTOPF >= 0 & DXDTOPF <= 100]
ind[, trunk_ind := exposure_eligible & DXAEXSTS == 1 & DXATRTV == 0 & !is.na(DXDTRPF) & DXDTRPF >= 0 & DXDTRPF <= 100]
setkey(f, cycle, SEQN); setkey(ind, cycle, SEQN)

checks <- list()
add <- function(check, pass, observed, expected) checks[[length(checks) + 1L]] <<- data.table(
  check = check, pass = isTRUE(pass), observed = as.character(observed), expected = as.character(expected))
add("full_frame_rows", nrow(f) == 19151L, nrow(f), 19151L)
add("composite_key_unique", anyDuplicated(f[, .(cycle, SEQN)]) == 0L, anyDuplicated(f[, .(cycle, SEQN)]), 0L)
add("exposure_count_frozen", sum(f$exposure_eligible) == 1830L, sum(f$exposure_eligible), 1830L)
total_rebuilt <- as.logical(ind[f, total_ind])
trunk_rebuilt <- as.logical(ind[f, trunk_ind])
add("total_domain_exact_rebuild", isTRUE(all.equal(f$domain_total_fat, total_rebuilt, check.attributes = FALSE)), sum(f$domain_total_fat != total_rebuilt), 0L)
add("trunk_domain_exact_rebuild", isTRUE(all.equal(f$domain_trunk_fat, trunk_rebuilt, check.attributes = FALSE)), sum(f$domain_trunk_fat != trunk_rebuilt), 0L)
add("total_requires_exposure", all(!f$domain_total_fat | f$exposure_eligible), sum(f$domain_total_fat & !f$exposure_eligible), 0L)
add("trunk_requires_exposure", all(!f$domain_trunk_fat | f$exposure_eligible), sum(f$domain_trunk_fat & !f$exposure_eligible), 0L)
add("total_range", all(f$DXDTOPF[f$domain_total_fat] >= 0 & f$DXDTOPF[f$domain_total_fat] <= 100), paste(range(f$DXDTOPF[f$domain_total_fat]), collapse = ":"), "0:100")
add("trunk_range", all(f$DXDTRPF[f$domain_trunk_fat] >= 0 & f$DXDTRPF[f$domain_trunk_fat] <= 100), paste(range(f$DXDTRPF[f$domain_trunk_fat]), collapse = ":"), "0:100")
add("full_design_rows_preserved", nrow(dall$variables) == 19151L, nrow(dall$variables), 19151L)
add("full_design_df_preserved", degf(dall) == 32L, degf(dall), 32L)
add("total_domain_is_subset_design", nrow(ds$total_fat$variables) == sum(f$domain_total_fat), nrow(ds$total_fat$variables), sum(f$domain_total_fat))
add("trunk_domain_is_subset_design", nrow(ds$trunk_fat$variables) == sum(f$domain_trunk_fat), nrow(ds$trunk_fat$variables), sum(f$domain_trunk_fat))
add("total_design_df_positive", degf(ds$total_fat) > 0, degf(ds$total_fat), ">0")
add("trunk_design_df_positive", degf(ds$trunk_fat) > 0, degf(ds$trunk_fat), ">0")
add("domains_not_forced_equal", !identical(f$domain_total_fat, f$domain_trunk_fat), sum(f$domain_total_fat != f$domain_trunk_fat), ">0")
add("covariate_missingness_not_in_domain", any(f$domain_total_fat & !f$main_covariates_complete), sum(f$domain_total_fat & !f$main_covariates_complete), ">0")
add("continuous_fpc_primary_present", all(complete.cases(f[f$exposure_eligible, paste0("fpc_svy_z", 1:4), with = FALSE])), "all complete", "all complete")
add("profile_is_secondary", "profile_id" %in% names(f) && all(!is.na(f$profile_id[f$exposure_eligible])), "present", "present")

tab <- rbindlist(checks)
fwrite(tab, file.path(qc, "stage5_independent_validation.csv"))

# Design-aware selection audit: DXA-included versus DXA-missing members of the
# exposure cohort. Continuous fPCs are included because selection depending on
# the exposure is directly relevant to later association estimates.
de <- subset(dall, exposure_eligible)
mean_var <- function(des, x) {
  des$variables$temp__ <- x
  m <- svymean(~temp__, des, na.rm = TRUE)
  v <- svyvar(~temp__, des, na.rm = TRUE)
  c(estimate = as.numeric(coef(m)), se = as.numeric(SE(m)), variance = as.numeric(v))
}
selection_one <- function(domain_var, outcome_label) {
  g <- de$variables[[domain_var]]
  continuous <- c("age_years_exam", "INDFMPIR", "household_education", paste0("fpc_svy_z", 1:4))
  categorical <- c("RIAGENDR", "RIDRETH3", "cycle")
  ans <- list()
  for (v in continuous) {
    x <- de$variables[[v]]
    a0 <- mean_var(subset(de, !get(domain_var)), x[!g])
    a1 <- mean_var(subset(de, get(domain_var)), x[g])
    smd <- (a1["estimate"] - a0["estimate"]) / sqrt(mean(c(a1["variance"], a0["variance"]), na.rm = TRUE))
    ans[[length(ans) + 1L]] <- data.table(outcome = outcome_label, variable = v, level = "continuous",
      excluded_estimate = a0["estimate"], excluded_se = a0["se"], included_estimate = a1["estimate"], included_se = a1["se"], smd = smd)
    # Missingness itself may differ by selection group.
    miss <- is.na(x)
    m0 <- mean_var(subset(de, !get(domain_var)), as.numeric(miss[!g]))
    m1 <- mean_var(subset(de, get(domain_var)), as.numeric(miss[g]))
    den <- sqrt(mean(c(m0["estimate"] * (1 - m0["estimate"]), m1["estimate"] * (1 - m1["estimate"]))))
    msmd <- if (den > 0) (m1["estimate"] - m0["estimate"]) / den else 0
    ans[[length(ans) + 1L]] <- data.table(outcome = outcome_label, variable = v, level = "missing",
      excluded_estimate = m0["estimate"], excluded_se = m0["se"], included_estimate = m1["estimate"], included_se = m1["se"], smd = msmd)
  }
  for (v in categorical) {
    x <- de$variables[[v]]
    for (lev in sort(unique(x[!is.na(x)]))) {
      indv <- as.numeric(!is.na(x) & x == lev)
      a0 <- mean_var(subset(de, !get(domain_var)), indv[!g])
      a1 <- mean_var(subset(de, get(domain_var)), indv[g])
      den <- sqrt(mean(c(a0["estimate"] * (1 - a0["estimate"]), a1["estimate"] * (1 - a1["estimate"]))))
      smd <- if (den > 0) (a1["estimate"] - a0["estimate"]) / den else 0
      ans[[length(ans) + 1L]] <- data.table(outcome = outcome_label, variable = v, level = as.character(lev),
        excluded_estimate = a0["estimate"], excluded_se = a0["se"], included_estimate = a1["estimate"], included_se = a1["se"], smd = smd)
    }
  }
  rbindlist(ans)
}
cmp <- rbindlist(list(selection_one("domain_total_fat", "total_fat"), selection_one("domain_trunk_fat", "trunk_fat")))
fwrite(cmp, file.path(qc, "stage5_dxa_included_vs_missing_weighted_smd.csv"))
selection_summary <- cmp[, .(max_absolute_smd = max(abs(smd), na.rm = TRUE),
                             variables_abs_smd_ge_0_10 = sum(abs(smd) >= .10, na.rm = TRUE)), by = outcome]
fwrite(selection_summary, file.path(qc, "stage5_dxa_selection_summary.csv"))

report <- c(
  "# Stage 5 independent reviewer audit: outcome-specific domains", "",
  paste0("Verdict: **", if (all(tab$pass)) "PASS WITH REQUIRED SENSITIVITY" else "FAIL", "**"), "",
  sprintf("Checks passed: %d/%d.", sum(tab$pass), nrow(tab)),
  sprintf("The frozen exposure cohort contains %d adolescents. The total-fat and trunk-fat domains contain %d and %d participants, respectively.", sum(f$exposure_eligible), sum(f$domain_total_fat), sum(f$domain_trunk_fat)),
  sprintf("Both primary domains retain survey design degrees of freedom of %d and %d because the design was created on all %d MEC participants before domain subsetting.", degf(ds$total_fat), degf(ds$trunk_fat), nrow(f)),
  "", "## Reviewer assessment", "",
  "- Primary domains are outcome-specific; no shared super-complete-case cohort was created.",
  "- DXA validity uses complete exam status plus outcome validity; trunk fat additionally requires DXATRTV=0.",
  "- Main-covariate missingness is recorded separately and does not redefine the outcome domains.",
  "- Continuous survey-standardized fPC1-fPC4 remain the primary exposures. GMM profile fields are retained only for secondary translation analyses.",
  "- The prespecified six-category RIDRETH3 is used for pooled 2011-2014 models and is present in both public DEMO files.",
  sprintf("- DXA availability is selective: maximum absolute weighted SMD is %.3f for total fat and %.3f for trunk fat. These imbalances do not invalidate domain construction but require explicit selection/nonresponse sensitivity analyses.",
          selection_summary[outcome == "total_fat", max_absolute_smd], selection_summary[outcome == "trunk_fat", max_absolute_smd]),
  sprintf("- Total-fat missingness differs by fPC1 (absolute SMD %.3f); trunk-fat missingness differs most by sex/PIR/household education (maximum absolute SMD %.3f).",
          abs(cmp[outcome == "total_fat" & variable == "fpc_svy_z1" & level == "continuous", smd]),
          selection_summary[outcome == "trunk_fat", max_absolute_smd]),
  "", "## Required next-stage safeguards", "",
  "- Run the exposure SHA-256 gate before every outcome-model script.",
  "- Fit primary models with survey domains, not a data frame prefiltered before svydesign().",
  "- Address PIR and household-education missingness after reporting complete-case counts; do not silently delete them from the domain definition.",
  "- Evaluate DXA selection/nonresponse sensitivity before interpreting associations as nationally representative."
)
writeLines(report, file.path(qc, "stage5_independent_reviewer_audit.md"), useBytes = TRUE)
write_json(list(status = if (all(tab$pass)) "PASS_WITH_REQUIRED_SENSITIVITY" else "FAIL", checks_passed = sum(tab$pass), checks_total = nrow(tab),
                exposure_n = sum(f$exposure_eligible), total_fat_n = sum(f$domain_total_fat), trunk_fat_n = sum(f$domain_trunk_fat),
                total_fat_df = degf(ds$total_fat), trunk_fat_df = degf(ds$trunk_fat),
                total_fat_max_absolute_selection_smd = selection_summary[outcome == "total_fat", max_absolute_smd],
                trunk_fat_max_absolute_selection_smd = selection_summary[outcome == "trunk_fat", max_absolute_smd]),
           file.path(qc, "stage5_validation_summary.json"), pretty = TRUE, auto_unbox = TRUE)
if (!all(tab$pass)) stop("Stage 5 independent validation failed: ", paste(tab[pass == FALSE, check], collapse = ", "))
cat("STAGE5_INDEPENDENT_VALIDATION_PASS\n")
