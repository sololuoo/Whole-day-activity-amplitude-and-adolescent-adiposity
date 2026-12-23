cfg<-jsonlite::fromJSON('config.json');src<-cfg$source_root
p<-read.csv('private_derived/person_mims_metrics.csv');s<-read.csv(file.path(src,'data_derived/stage4_exposure/fpca_scores.csv'))
d<-merge(p,s,by=c('cycle','SEQN'));stopifnot(nrow(d)==1830)
dir.create('results/diagnostic_figures',showWarnings=FALSE)
draw<-function(name,fun,width=10,height=6) {
 for(ext in c('pdf','png')) {
  path<-file.path('results/diagnostic_figures',paste0(name,'.',ext))
  if(ext=='pdf')pdf(path,width=width,height=height,pointsize=10,useDingbats=FALSE) else png(path,width=width,height=height,units='in',res=150,type='cairo',pointsize=10)
  fun();dev.off()
 }
}
draw('exposure_scatter',function(){
 par(mfrow=c(2,3),mar=c(5,4,2,1),cex=.9)
 ys<-c('fpc_svy_z1','fpc_svy_z1','peak60_mims','fpc_svy_z2','fpc_svy_z3','fpc_svy_z4');xs<-c('daily_mims','peak60_mims',rep('daily_mims',4))
 for(i in 1:6)plot(d[[xs[i]]],d[[ys[i]]],xlab=xs[i],ylab=ys[i],pch=16,cex=.4,col=adjustcolor('black',alpha.f=.25),main='n=1830; unweighted points')
})
draw('original_unit_distributions',function(){
 par(mfrow=c(1,3),mar=c(5,4,2,1),cex=.9)
 for(x in c('daily_mims','peak60_mims','mean_valid_minutes'))hist(d[[x]],breaks=30,xlab=x,ylab='Unweighted participant count',main=x,col='gray80',border='white')
},height=3.6)
for(nm in c('total_fat','trunk_fat'))draw(paste0('residuals_',nm),function(){
 par(mfrow=c(1,3),mar=c(5,4,2,1),cex=.9)
 for(id in c('M2','M3','M4')){z<-read.csv(paste0('private_derived/influence_complete_case_',nm,'_',id,'.csv'));plot(z$fitted,z$residual,pch=16,cex=.4,col=adjustcolor('black',alpha.f=.25),xlab='Fitted fat percentage (%)',ylab='Residual (percentage points)',main=paste(nm,id,'n=',nrow(z)));abline(h=0,lty=2,col='gray50')}
},height=3.6)
d$valid_minute_group<-cut(d$mean_valid_minutes,breaks=c(1199.999,1260,1320,1380,1440),include.lowest=TRUE)
rows<-list();groups<-c(list(all=d),split(d,d$valid_minute_group,drop=TRUE))
for(g in names(groups))for(x in c('daily_mims','peak60_mims','daily_std1440','mean_valid_minutes')) {
 z<-groups[[g]];a<-z[[x]];w<-z$WTMEC4YR;mu<-weighted.mean(a,w);o<-order(a);cw<-cumsum(w[o])/sum(w);qs<-approx(cw,a[o],xout=c(.25,.5,.75),rule=2,ties='ordered')$y
 rows[[paste(g,x)]]<-data.frame(group=g,metric=x,n=nrow(z),weighted_mean=mu,weighted_sd=sqrt(weighted.mean((a-mu)^2,w)),q25=qs[1],median=qs[2],q75=qs[3])
}
write.csv(do.call(rbind,rows),'results/metric_distributions_by_valid_minutes.csv',row.names=FALSE)
writeLines('Provisional diagnostics, not journal submission layouts. Scatter, histograms and residual points are unweighted participant displays; formal models and summary tables use survey weights. No exclusions or outcome-guided smoothing. All labels >=8pt, original units shown. Private influence tables are not copied locally. Histograms use R pretty breaks around requested 30 bins. Valid-minute strata <=1260,1260-1320,1320-1380,>1380.','results/diagnostic_figures/README.txt')
cat('DIAGNOSTIC_PLOTS_PASS\n')
