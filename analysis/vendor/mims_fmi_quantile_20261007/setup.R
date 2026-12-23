project<-'@STAGE_ROOT@/mims_fmi_quantile_20261007'
lib<-file.path(project,'r_library');dir.create(lib,showWarnings=FALSE,mode='0700');.libPaths(c(lib,.libPaths()))
for(p in c('SparseM','MatrixModels','quantreg'))if(!requireNamespace(p,quietly=TRUE))install.packages(p,lib=lib,repos='https://cloud.r-project.org',dependencies=FALSE,Ncpus=2)
stopifnot(requireNamespace('quantreg',quietly=TRUE))
dir.create(file.path(project,'results'),showWarnings=FALSE)
write.csv(as.data.frame(installed.packages()[,c('Package','Version','LibPath')]),file.path(project,'results/package_snapshot.csv'),row.names=FALSE)
cat('PROJECT_LIBRARY_SETUP_PASS\n')
