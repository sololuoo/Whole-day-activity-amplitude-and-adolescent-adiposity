#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[[1]] else ".", mustWork = TRUE)
suppressPackageStartupMessages({library(data.table); library(yaml); library(jsonlite)})
source(file.path(root, "scripts", "stage4_utils.R"))
source(file.path(root, "scripts", "stage5_gmm_utils.R"))

contract_path <- file.path(root, "config", "figure12_submission_contract_v1.yml")
stopifnot(file.exists(contract_path))
contract <- read_yaml(contract_path)
if (!identical(contract$backend, "R")) stop("BACKEND_CONTRACT_FAIL")

run_freeze_guard(root)
audit <- fromJSON(file.path(root, "results/qc/stage5_gmm_stability_v2/stage5_gmm_enhanced_audit_summary.json"))
if (!identical(audit$status, "PASS") || !isTRUE(audit$continuous_fpc_remains_primary) ||
    !identical(audit$gmm_role, contract$figure_2$gmm_role) || !isTRUE(audit$original_freeze_unchanged)) {
  stop("FROZEN_GMM_AUDIT_FAIL")
}

for (rel in names(contract$inputs)) {
  path <- file.path(root, rel)
  if (!file.exists(path)) stop("INPUT_MISSING: ", rel)
  observed <- sha256_file(path)
  expected <- unname(unlist(contract$inputs[[rel]]))
  if (!identical(observed, expected)) stop("INPUT_HASH_MISMATCH: ", rel)
}

missing <- unlist(contract$expected_outputs)[!file.exists(file.path(root, unlist(contract$expected_outputs)))]
if (length(missing)) stop("EXPECTED_OUTPUT_MISSING: ", paste(missing, collapse = ", "))

out <- file.path(root, "results/manuscript_integration/figure12_v1")
fig <- file.path(root, "figures/manuscript_integration/figure12_v1")
f1a <- fread(file.path(out, "figure1_panel_a_flow.csv"))
stopifnot(identical(f1a$n, c(19151L, 2636L, 2352L, 2149L, 1830L)))
f1b <- fread(file.path(out, "figure1_panel_b_mean_curve.csv"))
stopifnot(nrow(f1b) == 288L, all(c("minute_of_day","mean_mims","q05_mims","q95_mims") %in% names(f1b)))
obj <- readRDS(file.path(root, "data_derived/stage4_exposure/stage4_fpca_objects.rds"))
stopifnot(nrow(obj$Y) == 1830L, ncol(obj$Y) == 288L)
stopifnot(max(abs(f1b$mean_mims - colMeans(obj$Y))) < 1e-10)
stopifnot(max(abs(f1b$q05_mims - apply(obj$Y, 2, quantile, probs=.05, names=FALSE))) < 1e-10)
stopifnot(max(abs(f1b$q95_mims - apply(obj$Y, 2, quantile, probs=.95, names=FALSE))) < 1e-10)
f1c <- fread(file.path(out, "figure1_panel_c_fpca_effects.csv"))
stopifnot(nrow(f1c) == 1152L, setequal(unique(f1c$component), paste0("fPC", 1:4)))
stopifnot(abs(max(f1c$cumulative_variance) - 0.826707517448615) < 1e-12)
stopifnot(!any(grepl("Yeung|stability", names(f1c), ignore.case=TRUE)))

f2a <- fread(file.path(out, "figure2_panel_a_profiles.csv"))
stopifnot(nrow(f2a) == 864L, uniqueN(f2a$profile_id) == 3L,
          all(f2a$lower_95 <= f2a$weighted_mean_mims), all(f2a$upper_95 >= f2a$weighted_mean_mims))
f2b <- fread(file.path(out, "figure2_panel_b_profile_summary.csv"))
stopifnot(nrow(f2b) == 3L, sum(f2b$n) == 1830L, abs(sum(f2b$weighted_fraction)-1) < 1e-6)
f2c <- fread(file.path(out, "figure2_panel_c_bootstrap_ari.csv"))
stopifnot(setequal(unique(f2c$candidate_key), c("3_VVE","4_VVE")), nrow(f2c) == 400L,
          all(f2c$success), all(table(f2c$candidate_key) == 200L))
summ <- f2c[, .(median=median(ari), q025=quantile(ari,.025), q975=quantile(ari,.975)), by=candidate_key]
g3 <- summ[candidate_key == "3_VVE"]
g4 <- summ[candidate_key == "4_VVE"]
stopifnot(abs(g3$median - 0.7738573) < 1e-6, abs(g3$q025 - 0.1648543) < 1e-6,
          abs(g4$median - 0.6199018) < 1e-6, abs(g4$q025 - 0.1738887) < 1e-6)

numbering <- read_yaml(file.path(out, "main_figure_numbering.yml"))
stopifnot(identical(numbering$stage14_secondary_outcome_forest, "supplementary_S8_pending"))
for (p in list.files(fig, full.names=TRUE)) {
  if (file.info(p)$size < 1000) stop("EXPORT_TOO_SMALL: ", basename(p))
}
for (p in list.files(fig, pattern="[.]svg$", full.names=TRUE)) {
  if (!any(grepl("<text", readLines(p, warn=FALSE), fixed=TRUE))) stop("SVG_TEXT_NOT_EDITABLE: ", basename(p))
}

qc_dir <- file.path(root, "results/qc/submission_integration/figure12_v1")
dir.create(qc_dir, recursive=TRUE, showWarnings=FALSE)
report <- list(status="PASS", backend="R", exposure_freeze="PASS", gmm_freeze="PASS",
               figure1=list(n=1830L, timepoints=288L, components=4L, cumulative_variance=0.826707517448615),
               figure2=list(selected="3_VVE", sensitivity="4_VVE", bootstrap_replicates_per_candidate=200L,
                            g3_median_ari=unname(g3$median), g3_q025_ari=unname(g3$q025), g3_q975_ari=unname(g3$q975),
                            g4_median_ari=unname(g4$median), g4_q025_ari=unname(g4$q025), g4_q975_ari=unname(g4$q975),
                            gmm_role=contract$figure_2$gmm_role),
               stage14_disposition=numbering$stage14_secondary_outcome_forest,
               validated_at_utc=format(Sys.time(), tz="UTC", usetz=TRUE))
write_json(report, file.path(qc_dir, "figure12_submission_validation.json"), auto_unbox=TRUE, pretty=TRUE, digits=12)
cat("FIGURE12_SUBMISSION_VALIDATION_PASS\n")
