cfg<-jsonlite::fromJSON('config.json');source('benchmark_utils.R')
f<-readRDS(file.path(cfg$source_root,'data_derived/stage6_covariates_mi/mec_stage6_encoded_frame.rds'))
all<-svydesign(~SDMVPSU,strata=~SDMVSTRA,weights=~WTMEC4YR,nest=TRUE,data=f)
ds<-all[all$variables$domain_total_fat_cc%in%TRUE,];mod<-svyglm(DXDTOPF~age_years_exam,ds)
a<-model.response(model.frame(mod));b<-ds$variables$DXDTOPF
cat('names_response=',length(names(a)),' names_domain=',length(names(b)),' max_value_difference=',max(abs(as.numeric(a)-as.numeric(b))),' design_variables_identical=',identical(mod$survey.design$variables,ds$variables),'\n')
