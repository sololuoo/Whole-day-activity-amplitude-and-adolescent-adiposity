# Metadata-driven variance correction; no refitting or new hypotheses.
.libPaths(c('@STAGE_ROOT@/mims_fmi_quantile_20261007/r_library',.libPaths()));source('qr_functions.R')
out<-'results/MI_scale_corrected';if(dir.exists(out))stop('Corrected variance outputs already exist: preserve')
dir.create(out);orig<-readRDS('private_derived/MI_pooled.rds');repfull<-readRDS('private_derived/full_replicate_design.rds');stopifnot(ncol(weights(repfull,type='analysis'))==999,all(repfull$rscales==1),abs(repfull$scale-1/998)<1e-14)
factor<-(998/398)/(999/399);mods<-orig$models
for(i in seq_along(mods))mods[[i]]$V<-mods[[i]]$V*factor
Q<-do.call(rbind,lapply(mods,'[[','theta'));theta<-colMeans(Q);names(theta)<-colnames(Q);U<-Reduce('+',lapply(mods,'[[','V'))/40;B<-cov(Q);T<-U+1.025*B
pool<-function(L){b<-drop(L%*%theta);u<-diag(L%*%U%*%t(L));bv<-diag(L%*%B%*%t(L));total<-u+1.025*bv;lambda<-1.025*bv/total;dfold<-ifelse(lambda<1e-14,Inf,39/lambda^2);dfobs<-(12/14)*11*(1-lambda);df<-1/(1/dfold+1/dfobs);se<-sqrt(total);data.table(estimate=b,se=se,lower_95=b+qt(.025,df)*se,upper_95=b+qt(.975,df)*se,p_raw=2*pt(-abs(b/se),df),df=df,missing_information=lambda,within_variance=u,between_variance=bv,scenario='MI40',n=1628,B=399,status='APPROXIMATE_MI_SENSITIVITY')}
co<-pool(diag(6));co[,`:=`(term=sub('@.*','',names(theta)),tau=as.numeric(sub('.*@','',names(theta))),p_holm6=p.adjust(p_raw,'holm'))];L<-contrast_matrix(theta);ct<-pool(L);ct[,`:=`(term=rownames(L),contrast='Q75_minus_Q25',p_holm2=p.adjust(p_raw,'holm'))]
fwrite(co,file.path(out,'MI_quantile_coefficients.csv'));fwrite(ct,file.path(out,'MI_quantile_heterogeneity.csv'))
for(nm in c('U','B','T'))fwrite(data.table(coefficient=names(theta),get(nm),check.names=FALSE),file.path(out,paste0('MI_covariance_',nm,'.csv')))
saveRDS(list(theta=theta,U=U,B=B,T=T,models=mods,variance_scale_factor=factor),'private_derived/MI_pooled_scale_corrected.rds')
fwrite(data.table(B_full=999,B_subset=399,scale_full=repfull$scale,old_scale=repfull$scale*999/399,corrected_scale=repfull$scale*998/398,covariance_multiplier=factor,point_estimates_changed=FALSE,refits=0),'results/SUBSET_SCALE_CORRECTION.csv')
primary<-readRDS('private_derived/primary_models.rds');screen<-list()
for(s in names(primary)){m<-primary[[s]];vol<-if(s=='primary')'daily_mims_z'else'daily_std1440_z';ix<-exposure_indices(m$theta,vol);for(nb in c(399,499)){VV<-joint_cov(m$replicates[1:nb,ix,drop=FALSE],m$theta[ix],repfull$scale*998/(nb-1),repfull$rscales[1:nb]);ratio<-sqrt(diag(VV)/diag(m$V[ix,ix]));screen[[paste(s,nb)]]<-data.table(scenario=s,coefficient=names(m$theta)[ix],B_subset=nb,SE_subset_over_full999=ratio,flag=ratio<.8|ratio>1.25)}}
fwrite(rbindlist(screen),'results/bootstrap_MC_stability_corrected.csv');stopifnot(!any(rbindlist(screen)$flag),max(abs(theta-orig$theta))==0)
write_json(list(status='PASS',m=40,B=399,successful_replicate_fits=15960,scale_metadata='1/(B-1)',covariance_multiplier=factor,point_estimates_unchanged=TRUE,refitted_models=0,authoritative_MI_directory=out),file.path(out,'MI_COMPLETE.json'),auto_unbox=TRUE,pretty=TRUE)
cat('SUBSET_SCALE_CORRECTION_PASS; original outputs preserved\n')
