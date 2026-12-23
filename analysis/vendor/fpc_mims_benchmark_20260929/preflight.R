args <- commandArgs(TRUE); cfg <- jsonlite::fromJSON(args[1]); root <- cfg$source_root
pkgs <- c('survey','data.table','yaml','jsonlite','mice','mitools','ggplot2')
stopifnot(all(vapply(pkgs, requireNamespace, logical(1), quietly=TRUE)))
cat('R_VERSION ', R.version.string, '\n')
print(vapply(pkgs,function(p) as.character(packageVersion(p)),character(1)))
for (script in c('19_verify_exposure_freeze.R','23_verify_stage5_domain_freeze.R','25_verify_stage6_covariate_mi_freeze.R','30a_verify_selection_weight_freeze.R')) {
 z <- system2(file.path(R.home('bin'),'Rscript'),c(file.path(root,'scripts',script),root),stdout=TRUE,stderr=TRUE)
 cat(paste(z,collapse='\n'),'\n'); stopifnot(is.null(attr(z,'status')))
}
f <- readRDS(file.path(root,'data_derived/stage6_covariates_mi/mec_stage6_encoded_frame.rds'))
cat('FRAME_COLUMNS\n'); print(names(f)); cat('FRAME_N ',nrow(f),'\n')
for (nm in c('total_fat','trunk_fat')) {
 cat(nm, ' CC ', sum(f[[paste0('domain_',nm,'_cc')]]), ' domain ',sum(f[[paste0('domain_',nm)]]),'\n')
 obj <- readRDS(file.path(root,'data_derived/stage6_covariates_mi',paste0('mi_',nm,'.rds')))
 cat('MI_OBJECT_NAMES '); print(names(obj)); cat('IMPUTATIONS ',length(obj$completed),'\n'); print(names(obj$completed[[1]]))
}
w <- readRDS(file.path(root,'data_derived/stage8_selection_weights/selection_weights.rds'))
cat('SELECTION_COLUMNS\n'); print(names(w)); cat('PREFLIGHT_PASS\n')
