f<-readRDS('@CORE_STAGE@/data_derived/stage6_covariates_mi/mec_stage6_encoded_frame.rds')
print(table(f$cycle));print(table(f$DXAEXSTS,useNA='ifany'));print(table(f$BMIHT,useNA='ifany'))
