#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly=TRUE); root <- normalizePath(if(length(args))args[[1]]else".",mustWork=TRUE)
source(file.path(root,"scripts","stage14_utils.R")); gate <- stage14_gate(root); source(file.path(root,"scripts","stage4_utils.R"))
f <- as.data.table(readRDS(file.path(root,"data_derived","stage14_secondary_outcomes","mec_stage14_secondary_outcomes.rds")))
qc <- file.path(root,"results","qc","stage14_secondary_outcomes")
checks <- list(
  frame_n=nrow(f)==19151L,
  exposure_n=sum(f$exposure_eligible %in% TRUE)==1830L,
  unique_id=!anyDuplicated(f$SEQN),
  exact_lms_match=all(!is.na(f[domain_bmiz==TRUE, l])),
  bmiz_domain=sum(f$domain_bmiz)==1809L,
  whtr_domain=sum(f$domain_whtr)==1777L,
  obesity_domain=sum(f$domain_obesity)==1809L,
  bmiz_cc=sum(f$domain_bmiz_cc)==1654L,
  whtr_cc=sum(f$domain_whtr_cc)==1626L,
  obesity_cc=sum(f$domain_obesity_cc)==1654L,
  whtr_plausible=all(f[domain_whtr==TRUE, whtr>0.25 & whtr<1.20]),
  bmi_finite=all(is.finite(f[domain_bmiz==TRUE,bmi_z_cdc2000])),
  independent_domains=!identical(which(f$domain_bmiz),which(f$domain_whtr)),
  exposure_scores_untouched=all(vapply(stage14_fpc_terms,function(v)all(is.finite(f[exposure_eligible==TRUE,get(v)])),logical(1))),
  full_design_df=degf(stage14_design(f))==32L
)
agreement <- f[domain_obesity & !is.na(obesity_custom_cdc2000), mean(obesity_official==obesity_custom_cdc2000)]
delta <- f[domain_obesity & !is.na(obesity_custom_cdc2000) & obesity_official!=obesity_custom_cdc2000,
           .(SEQN,RIDEXAGM,RIAGENDR,BMXBMI,BMDBMIC,bmi_z_cdc2000,bmi_percentile_cdc2000)]
fwrite(delta,file.path(qc,"official_custom_obesity_discrepancies.csv"))
chk <- data.table(check=names(checks),pass=unlist(checks),detail=NA_character_)
chk <- rbind(chk,data.table(check="official_custom_obesity_agreement_reported",pass=TRUE,detail=sprintf("%.5f",agreement)))
fwrite(chk,file.path(qc,"domain_validation_checks.csv"))
if (!all(unlist(checks))) stop("Domain validation failed: ",paste(names(checks)[!unlist(checks)],collapse=", "))
m <- read_yaml(file.path(qc,"domain_manifest.yml")); m$status <- "PASS"; m$validation <- list(official_custom_agreement=agreement, discrepancies=nrow(delta), reviewer_note="Discrepancies retained and reported; official BMDBMIC defines the obesity outcome")
write_yaml(m,file.path(qc,"domain_manifest.yml"))
cat("STAGE14_SECONDARY_DOMAINS_PASS\n")
