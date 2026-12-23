#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[[1]] else ".", mustWork = TRUE)
suppressPackageStartupMessages({library(data.table); library(haven); library(yaml); library(jsonlite)})
cfg <- read_yaml(file.path(root, "config", "analysis.yml"))
raw <- cfg$raw_dir
qc <- file.path(root, "results", "qc", "stage5_domains")
dir.create(qc, recursive = TRUE, showWarnings = FALSE)

# The exposure integrity gate must be the first executable analysis action.
gate <- system2("Rscript", c(file.path(root, "scripts", "19_verify_exposure_freeze.R"), root),
                stdout = TRUE, stderr = TRUE)
if (!any(grepl("EXPOSURE_FREEZE_GATE_PASS", gate, fixed = TRUE))) stop("Exposure freeze gate failed")

files <- CJ(cycle = c("G", "H"), module = c("DXX", "DXXAG", "BMX"))
files[, path := file.path(raw, paste0(module, "_", cycle, ".XPT"))]
stopifnot(all(file.exists(files$path)))

vars <- list(); counts <- list(); keys <- list()
for (i in seq_len(nrow(files))) {
  z <- as.data.table(read_xpt(files$path[i]))
  vars[[i]] <- data.table(cycle = files$cycle[i], module = files$module[i],
    variable = names(z), label = vapply(z, function(x) {
      a <- attr(x, "label"); if (is.null(a)) NA_character_ else as.character(a)
    }, character(1)), storage = vapply(z, function(x) class(x)[1], character(1)))
  keys[[i]] <- data.table(cycle = files$cycle[i], module = files$module[i], rows = nrow(z),
    unique_seqn = uniqueN(z$SEQN), duplicate_seqn_rows = sum(duplicated(z$SEQN)), missing_seqn = sum(is.na(z$SEQN)))
  target <- intersect(c("DXAEXSTS", "DXATRTV", "DXDTOPF", "DXDTRPF", "BMDSTATS", "BMXBMI", "BMDBMIC", "BMXWAIST", "BMXHT"), names(z))
  for (v in target) {
    x <- z[[v]]
    tab <- as.data.table(table(value = x, useNA = "always"))
    tab[, `:=`(cycle = files$cycle[i], module = files$module[i], variable = v,
                variable_label = attr(x, "label"))]
    setcolorder(tab, c("cycle", "module", "variable", "variable_label", "value", "N"))
    counts[[length(counts) + 1L]] <- tab
  }
}
vtab <- rbindlist(vars, fill = TRUE)
fwrite(vtab, file.path(qc, "stage5_variable_dictionary.csv"))
fwrite(rbindlist(keys), file.path(qc, "stage5_input_key_audit.csv"))
fwrite(rbindlist(counts, fill = TRUE), file.path(qc, "stage5_raw_value_counts.csv"))

# Focused age-eligible audit joined to the established complete MEC frame.
mec <- as.data.table(readRDS(file.path(root, "data_derived", "mec_full_frame.rds")))
ad <- mec[eligible_age_primary == TRUE, .(cycle, SEQN, RIDEXAGM, RIAGENDR)]
audit_age <- list()
for (cy in c("G", "H")) {
  dx <- as.data.table(read_xpt(file.path(raw, paste0("DXX_", cy, ".XPT"))))
  bm <- as.data.table(read_xpt(file.path(raw, paste0("BMX_", cy, ".XPT"))))
  a <- merge(ad[cycle == cy], dx, by = "SEQN", all.x = TRUE, sort = FALSE)
  a <- merge(a, bm, by = "SEQN", all.x = TRUE, sort = FALSE, suffixes = c("", "_BMX"))
  audit_age[[cy]] <- data.table(cycle = cy, adolescent_mec_n = nrow(a),
    dxx_record_n = sum(!is.na(a$DXAEXSTS)), dxa_complete_exam_n = sum(a$DXAEXSTS == 1, na.rm = TRUE),
    total_fat_nonmissing_n = sum(!is.na(a$DXDTOPF)), total_fat_in_0_100_n = sum(a$DXDTOPF >= 0 & a$DXDTOPF <= 100, na.rm = TRUE),
    trunk_valid_code_n = sum(a$DXATRTV == 0, na.rm = TRUE), trunk_fat_nonmissing_n = sum(!is.na(a$DXDTRPF)),
    trunk_fat_in_0_100_n = sum(a$DXDTRPF >= 0 & a$DXDTRPF <= 100, na.rm = TRUE),
    bmx_record_n = sum(!is.na(a$BMDSTATS)), bmi_nonmissing_n = sum(!is.na(a$BMXBMI)),
    waist_nonmissing_n = sum(!is.na(a$BMXWAIST)), height_nonmissing_n = sum(!is.na(a$BMXHT)))
}
fwrite(rbindlist(audit_age), file.path(qc, "stage5_age_eligible_input_audit.csv"))

required <- c("SEQN", "DXAEXSTS", "DXATRTV", "DXDTOPF", "DXDTRPF")
for (cy in c("G", "H")) {
  got <- vtab[cycle == cy & module == "DXX", variable]
  if (!all(required %in% got)) stop("Missing required DXX variables in cycle ", cy, ": ", paste(setdiff(required, got), collapse = ", "))
}
write_json(list(status = "PASS", exposure_gate = "PASS", modules = nrow(files),
                required_dxx_variables = required),
           file.path(qc, "stage5_input_audit_summary.json"), pretty = TRUE, auto_unbox = TRUE)
cat("STAGE5_DOMAIN_INPUT_AUDIT_PASS\n")
