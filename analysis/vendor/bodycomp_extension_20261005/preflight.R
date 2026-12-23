src <- '@CORE_STAGE@'
p <- c('survey','data.table','haven','yaml','jsonlite','mice','mitools','ggplot2','patchwork','svglite','ragg')
print(setNames(vapply(p,requireNamespace,logical(1),quietly=TRUE),p))
f <- readRDS(file.path(src,'data_derived/stage6_covariates_mi/mec_stage6_encoded_frame.rds'))
print(names(f)); print(table(f$exposure_eligible)); print(head(f[,intersect(c('DXDTOFAT','DXDTOPF','DXDTOLE','DXDTOTV','age_years_exam'),names(f))]))
for(cy in c('G','H')) for(nm in c('DXX','DXXAG','BMX')) {
 d <- haven::read_xpt(paste0('@XPT_ROOT@/',nm,'_',cy,'.XPT'))
 cat(nm,cy,nrow(d),'\n'); print(names(d));
}
