suppressPackageStartupMessages({library(ggplot2);library(data.table);library(svglite)})
dir.create('figures',showWarnings=FALSE)
theme_set(theme_classic(base_size=10,base_family='sans')+theme(axis.text=element_text(size=9,colour='black'),axis.title=element_text(size=10),axis.title.x=element_text(margin=margin(t=8)),axis.title.y=element_text(margin=margin(r=7)),plot.title=element_text(size=11,face='bold'),plot.subtitle=element_text(size=9,margin=margin(b=6)),plot.caption=element_text(size=9,hjust=0,margin=margin(t=6)),legend.text=element_text(size=9),legend.title=element_blank(),legend.position='bottom',plot.margin=margin(10,12,10,10)))
pal<-c(D='#0072B2',P='#D55E00',S='#009E73')
labels<-c(total_fat='Total body fat (%)',trunk_fat='Trunk fat (%)',fmi='Fat mass index',almi='Appendicular lean mass index')
units<-c(total_fat='percentage points',trunk_fat='percentage points',fmi='kg/m²',almi='kg/m²')
savefig<-function(p,id,w,h){
 svglite(paste0('figures/',id,'.svg'),width=w/25.4,height=h/25.4);print(p);dev.off()
 cairo_pdf(paste0('figures/',id,'.pdf'),width=w/25.4,height=h/25.4,family='sans');print(p);dev.off()
 png(paste0('figures/',id,'.png'),width=w,height=h,units='mm',res=600,type='cairo');print(p);dev.off()
}
co<-fread('results/all_coefficients.csv');cv<-fread('results/cv/increment_summary.csv');cur<-fread('results/share_RCS_curves.csv')
rows<-data.table(model=c('D','DP','DS','DPS','P','DP','PS','DPS','S','DS','PS','DPS'),term=rep(c('D','P','S'),each=4),lab=c('Daily (C)','Daily (C + P)','Daily (C + S)','Daily (C + P + S)','Peak-60 (C)','Peak-60 (C + D)','Peak-60 (C + S)','Peak-60 (C + D + S)','SHARE30 (C)','SHARE30 (C + D)','SHARE30 (C + P)','SHARE30 (C + D + P)'),order=12:1)
for(nm in names(labels)){
 z<-merge(co[outcome==nm&scenario=='primary'&term%in%c('D','P','S')],rows,by=c('model','term'));stopifnot(nrow(z)==12,all(is.finite(z$lower_95)),all(z$lower_95<=z$estimate),all(z$estimate<=z$upper_95))
 p<-ggplot(z,aes(x=estimate,y=order,colour=term))+geom_vline(xintercept=0,colour='grey60',linetype='dashed',linewidth=.35)+geom_segment(aes(x=lower_95,xend=upper_95,yend=order),linewidth=.55)+geom_point(size=2.2)+scale_colour_manual(values=pal,guide='none')+scale_y_continuous(breaks=z$order,labels=z$lab,expand=expansion(add=.5))+labs(title=labels[nm],subtitle=paste0('Same sample (n = ',unique(z$n),'); common covariates'),x=paste0('Difference per 1 SD (',units[nm],')'),y=NULL,caption='Dots: estimates; lines: pointwise 95% CIs.\nC: common covariates; D: Daily; P: Peak-60; S: SHARE30.')
 savefig(p,paste0('Association_',nm),140,112)
 q<-cur[outcome==nm];stopifnot(nrow(q)==151,all(diff(q$share)>0))
 p<-ggplot(q,aes(x=share*100,y=estimate))+geom_hline(yintercept=0,colour='grey60',linetype='dashed',linewidth=.35)+geom_ribbon(aes(ymin=lower_95,ymax=upper_95),fill=pal['S'],alpha=.17)+geom_line(colour=pal['S'],linewidth=.7)+labs(title=labels[nm],subtitle='SHARE30 spline adjusted for C + Daily + Peak-60',x='SHARE30 (% of awake-day MIMS)',y=paste0('Difference (',units[nm],')'),caption='Reference: weighted median; band: pointwise 95% CI.\nCurve restricted to the 5th–95th exposure percentiles.')
 savefig(p,paste0('SHARE_curve_',nm),120,90)
 v<-cv[outcome==nm];v[,lab:=factor(added_term,levels=c('S','P','D'),labels=c('Add SHARE30 to C + D + P','Add Peak-60 to C + D + S','Add Daily to C + P + S'))]
 p<-ggplot(v,aes(x=mean_delta_R2,y=lab,colour=added_term))+geom_vline(xintercept=0,colour='grey60',linetype='dashed',linewidth=.35)+geom_segment(aes(x=delta_R2_split_p025,xend=delta_R2_split_p975,yend=lab),linewidth=.6)+geom_point(size=2.4)+scale_colour_manual(values=pal,guide='none')+labs(title=labels[nm],subtitle='Five-fold PSU-grouped internal CV; 50 repetitions',x='Change in out-of-fold R² (positive = improvement)',y=NULL,caption='Dot: paired mean; line: central 95% split range.\nSplit ranges are not population confidence intervals.')
 savefig(p,paste0('CV_increment_',nm),140,75)
}
writeLines(c('All plots are standalone single-panel figures.','Fonts explicitly 9–11 pt at native export dimensions.','Inputs: all_coefficients.csv, share_RCS_curves.csv, cv/increment_summary.csv.'),'figures/README.txt')
