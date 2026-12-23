#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[[1]] else ".", mustWork = TRUE)
source(file.path(root, "scripts", "stage14_utils.R"))
gate <- stage14_gate(root); source(file.path(root, "scripts", "stage4_utils.R"))
out <- file.path(root, "data_derived", "stage14_secondary_outcomes")
qc <- file.path(root, "results", "qc", "stage14_secondary_outcomes")
tab <- file.path(root, "results", "tables", "stage14_secondary_outcomes")
dir.create(out, recursive=TRUE, showWarnings=FALSE); dir.create(qc, recursive=TRUE, showWarnings=FALSE); dir.create(tab, recursive=TRUE, showWarnings=FALSE)

f <- as.data.table(readRDS(file.path(root, "data_derived", "stage6_covariates_mi", "mec_stage6_encoded_frame.rds")))
if (nrow(f) != 19151L || sum(f$exposure_eligible %in% TRUE) != 1830L) stop("Frozen frame/sample count changed")
if (!"full_row_index" %in% names(f)) f[, full_row_index := .I]

clean_names <- function(x) { names(x) <- tolower(gsub("[^A-Za-z0-9]+", "", names(x))); x }
lms <- clean_names(fread(file.path(root, gate$contract$cdc_reference$original_lms$file)))
ext <- clean_names(fread(file.path(root, gate$contract$cdc_reference$extended_2022$file)))
needed_lms <- c("sex","agemos","l","m","s","p95")
needed_ext <- c("sex","agemos","p95","sigma")
if (!all(needed_lms %in% names(lms))) stop("Unexpected original CDC LMS columns: ", paste(names(lms),collapse=","))
if (!all(needed_ext %in% names(ext))) stop("Unexpected extended CDC columns: ", paste(names(ext),collapse=","))
lms <- lms[, ..needed_lms]; ext <- ext[, ..needed_ext]
# The official bmiagerev.csv repeats its header between boys and girls, so
# fread conservatively imports all columns as character. Remove that header and
# fail on every other nonnumeric value rather than silently coercing it.
lms <- lms[tolower(sex) != "sex"]
for (v in needed_lms) set(lms, j=v, value=as.numeric(lms[[v]]))
for (v in needed_ext) set(ext, j=v, value=as.numeric(ext[[v]]))
if (nrow(lms)!=438L || nrow(ext)!=438L || anyNA(lms) || anyNA(ext)) stop("CDC reference numeric coercion/row-count validation failed")
setnames(ext, c("p95","sigma"), c("p95_ext","sigma_ext"))

f[, cdc_age_month := fifelse(is.finite(RIDEXAGM), RIDEXAGM + gate$contract$cdc_reference$completed_month_offset, NA_real_)]
f[, cdc_sex := as.integer(RIAGENDR)]
f <- merge(f, lms, by.x=c("cdc_sex","cdc_age_month"), by.y=c("sex","agemos"), all.x=TRUE, sort=FALSE)
f <- merge(f, ext, by.x=c("cdc_sex","cdc_age_month"), by.y=c("sex","agemos"), all.x=TRUE, sort=FALSE)
setorder(f, full_row_index)

f[, bmi_z_cdc2000 := fifelse(is.finite(BMXBMI) & is.finite(l) & is.finite(m) & is.finite(s) & BMXBMI>0,
                             fifelse(abs(l)<1e-12, log(BMXBMI/m)/s, ((BMXBMI/m)^l-1)/(l*s)), NA_real_)]
f[, bmi_percentile_cdc2000 := pnorm(bmi_z_cdc2000)*100]
f[, bmi_pct_p95 := fifelse(is.finite(BMXBMI) & is.finite(p95) & p95>0, 100*BMXBMI/p95, NA_real_)]
f[, bmi_ext_percentile := bmi_percentile_cdc2000]
f[is.finite(bmi_percentile_cdc2000) & bmi_percentile_cdc2000 >= 95 & is.finite(p95_ext) & is.finite(sigma_ext) & sigma_ext>0,
  bmi_ext_percentile := 90 + 10*pnorm((BMXBMI-p95_ext)/sigma_ext)]
f[, bmi_z_extended2022 := qnorm(pmin(pmax(bmi_ext_percentile/100, pnorm(-8.21)), pnorm(8.21)))]
f[, bmi_z_biv := is.finite(bmi_z_cdc2000) & (bmi_z_cdc2000 < -4 | bmi_z_cdc2000 > 8)]
f[, obesity_official := fifelse(BMDBMIC %in% 1:4, as.integer(BMDBMIC==4), NA_integer_)]
f[, obesity_custom_cdc2000 := fifelse(is.finite(bmi_percentile_cdc2000), as.integer(bmi_percentile_cdc2000>=95), NA_integer_)]
f[, whtr := fifelse(is.finite(BMXWAIST) & BMXWAIST>0 & is.finite(BMXHT) & BMXHT>0, BMXWAIST/BMXHT, NA_real_)]
f[, log_whtr := fifelse(is.finite(whtr) & whtr>0, log(whtr), NA_real_)]

f[, domain_bmiz := exposure_eligible %in% TRUE & is.finite(bmi_z_cdc2000)]
f[, domain_whtr := exposure_eligible %in% TRUE & is.finite(whtr)]
f[, domain_obesity := exposure_eligible %in% TRUE & !is.na(obesity_official)]
f[, domain_bmiz_cc := domain_bmiz & main_covariates_complete_encoded %in% TRUE]
f[, domain_whtr_cc := domain_whtr & main_covariates_complete_encoded %in% TRUE]
f[, domain_obesity_cc := domain_obesity & main_covariates_complete_encoded %in% TRUE]
f[, domain_bmiz_integer_age_sens := is.finite(bmi_z_cdc2000) & RIDAGEYR>=12 & RIDAGEYR<=19 & exposure_eligible %in% TRUE]

full_design <- stage14_design(f)
if (nrow(full_design$variables)!=19151L || degf(full_design)!=32L) stop("Full MEC survey design invariant failed")
saveRDS(f, file.path(out, "mec_stage14_secondary_outcomes.rds"), compress="xz")

flow <- data.table(stage=c("Full MEC frame","Age 144-239 months","Frozen valid PAX exposure","BMI-z domain","WHtR domain","Obesity domain"),
                   n=c(nrow(f),sum(f$eligible_age_primary %in% TRUE),sum(f$exposure_eligible %in% TRUE),sum(f$domain_bmiz),sum(f$domain_whtr),sum(f$domain_obesity)))
fwrite(flow,file.path(tab,"secondary_outcome_domain_flow.csv"))
cross <- f[domain_obesity==TRUE, .(n=.N, weighted_n=sum(WTMEC4YR)), by=.(obesity_official, obesity_custom_cdc2000)]
fwrite(cross,file.path(qc,"official_vs_custom_obesity_crosscheck.csv"))
wsd <- function(x,w) { mu <- weighted.mean(x,w); sqrt(sum(w*(x-mu)^2)/sum(w)) }
summ <- rbindlist(list(
  f[domain_bmiz==TRUE, .(outcome="BMI-z", n=.N, mean=weighted.mean(bmi_z_cdc2000,WTMEC4YR), sd=wsd(bmi_z_cdc2000,WTMEC4YR), q01=quantile(bmi_z_cdc2000,.01),q50=median(bmi_z_cdc2000),q99=quantile(bmi_z_cdc2000,.99))],
  f[domain_whtr==TRUE, .(outcome="WHtR", n=.N, mean=weighted.mean(whtr,WTMEC4YR), sd=wsd(whtr,WTMEC4YR), q01=quantile(whtr,.01),q50=median(whtr),q99=quantile(whtr,.99))],
  f[domain_obesity==TRUE, .(outcome="Obesity", n=.N, mean=weighted.mean(obesity_official,WTMEC4YR), sd=NA_real_, q01=NA_real_,q50=NA_real_,q99=NA_real_)]))
fwrite(summ,file.path(tab,"secondary_outcome_descriptive_summary.csv"))

files <- c(frame=file.path(out,"mec_stage14_secondary_outcomes.rds"), flow=file.path(tab,"secondary_outcome_domain_flow.csv"), crosscheck=file.path(qc,"official_vs_custom_obesity_crosscheck.csv"), summary=file.path(tab,"secondary_outcome_descriptive_summary.csv"))
write_yaml(list(status="FROZEN_PENDING_INDEPENDENT_VALIDATION", generated_at=format(Sys.time(),"%Y-%m-%dT%H:%M:%S%z"),
                contract_sha256=gate$contract_sha256, outcome_values_imputed=FALSE,
                counts=as.list(setNames(flow$n,flow$stage)), output_sha256=as.list(setNames(vapply(files,sha256_file,character(1)),names(files)))),
           file.path(qc,"domain_manifest.yml"))
cat("STAGE14_SECONDARY_DOMAINS_BUILT\n")
