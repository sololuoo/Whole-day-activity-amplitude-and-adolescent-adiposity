.libPaths(c('@STAGE_ROOT@/mims_fmi_quantile_20261007/r_library',.libPaths()));source('qr_functions.R')
o<-readRDS('@STAGE_ROOT@/bodycomp_extension_20261005/private_derived/stageA.rds');mask<-o$f$ok_fmi%in%TRUE&o$f$main_covariates_complete_encoded%in%TRUE;ds<-o$full[mask,];m<-readRDS('private_derived/primary_models.rds')$primary;X<-model.matrix(m$formula,ds$variables);y<-ds$variables$fmi;w<-weights(ds);cluster<-paste(ds$variables$SDMVSTRA,ds$variables$SDMVPSU);res<-list()
for(g in unique(cluster)){keep<-cluster!=g;r<-fit_qr(X[keep,,drop=FALSE],y[keep],w[keep]);stopifnot(r$ok);ix<-exposure_indices(r$coef);b<-r$coef[ix];delta<-drop(contrast_matrix(b)%*%b);res[[g]]<-data.table(excluded_PSU=g,n=sum(keep),rank=r$rank,Daily_Q75_minus_Q25=delta[1],Peak_Q75_minus_Q25=delta[2],Peak_Q75=b['peak60_mims_z@0.75'],solver_warnings=r$warnings)}
fwrite(rbindlist(res),'results/delete_PSU_coefficient_diagnostic.csv')
cat('DELETE_PSU_DIAGNOSTIC_COMPLETE: influence only, not jackknife inference\n')
