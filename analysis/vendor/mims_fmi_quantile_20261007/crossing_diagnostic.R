.libPaths(c('@STAGE_ROOT@/mims_fmi_quantile_20261007/r_library',.libPaths()));source('qr_functions.R')
o<-readRDS('@STAGE_ROOT@/bodycomp_extension_20261005/private_derived/stageA.rds');mask<-o$f$ok_fmi%in%TRUE&o$f$main_covariates_complete_encoded%in%TRUE;d<-o$full[mask,]$variables;w<-weights(o$full[mask,]);mods<-readRDS('private_derived/primary_models.rds');summaries<-list();support<-groups<-list()
wq<-function(x,w,p){a<-order(x);approx(cumsum(w[a])/sum(w),x[a],xout=p,rule=2,ties='ordered')$y}
for(s in names(mods)){
 m<-mods[[s]];X<-model.matrix(m$formula,d);q<-X%*%matrix(m$theta,nrow=ncol(X));bad<-q[,1]>q[,2]+1e-7|q[,2]>q[,3]+1e-7
 ref<-o$f$exposure_eligible%in%TRUE;vol<-if(s=='primary')'daily_mims_z'else'daily_std1440_z';central<-rep(TRUE,nrow(d))
 for(v in c(vol,'peak60_mims_z')){k<-wq(o$full$variables[[v]][ref],o$full$variables$WTMEC4YR[ref],c(.05,.95));central<-central&d[[v]]>=k[1]&d[[v]]<=k[2]}
 for(g in c('central_both_exposures','outside_central')){keep<-if(g=='central_both_exposures')central else !central;support[[paste(s,g)]]<-data.table(scenario=s,support=g,n=sum(keep),crossing_n=sum(bad&keep),weighted_crossing_fraction_within_support=sum(w[bad&keep])/sum(w[keep]),fraction_of_all_crossing_weight=sum(w[bad&keep])/sum(w[bad]))}
 dd<-d;dd$age_sex<-interaction(ifelse(dd$age_years_exam<16,'12_to15','16_to19'),dd$sex_f,drop=TRUE)
 for(v in c('race_f','season_f','age_sex'))for(level in unique(as.character(dd[[v]]))){keep<-as.character(dd[[v]])==level;nn<-sum(keep);bc<-sum(bad&keep);suppressed<-nn<10||(bc>0&&bc<5);groups[[paste(s,v,level)]]<-data.table(scenario=s,variable=v,level=level,n=nn,crossing_n=if(suppressed)NA_integer_ else bc,weighted_crossing_fraction=if(suppressed)NA_real_ else sum(w[bad&keep])/sum(w[keep]),small_cell_suppressed=suppressed)}
 for(group in c('all','crossing','noncrossing')){
  keep<-if(group=='all')rep(TRUE,nrow(d))else if(group=='crossing')bad else !bad
  for(v in c('fmi','daily_mims_z','peak60_mims_z','age_years_exam')){z<-d[[v]][keep];ww<-w[keep];summaries[[paste(s,group,v)]]<-data.table(scenario=s,group=group,variable=v,n=length(z),weighted_mean=sum(z*ww)/sum(ww),min=min(z),max=max(z))}
 }
 summaries[[paste(s,'predictions')]]<-data.table(scenario=s,group='all_predictions',variable='conditional_quantiles',n=nrow(d),weighted_mean=NA_real_,min=min(q),max=max(q),negative_prediction_count=sum(q<0),Q25_Q50_crossings=sum(q[,1]>q[,2]+1e-7),Q50_Q75_crossings=sum(q[,2]>q[,3]+1e-7))
}
fwrite(rbindlist(summaries,fill=TRUE),'results/crossing_support_diagnostic.csv')
fwrite(rbindlist(support),'results/crossing_central_support.csv');fwrite(rbindlist(groups),'results/crossing_covariate_groups.csv')
cat('CROSSING_DIAGNOSTIC_COMPLETE; no exclusions, rearrangement or new models\n')
