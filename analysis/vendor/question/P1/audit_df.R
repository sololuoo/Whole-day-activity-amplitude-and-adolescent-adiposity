suppressPackageStartupMessages({library(survey);library(splines);library(jsonlite)})
out<-commandArgs(TRUE)[1];d<-read.csv(file.path(out,'server_only_design_frame.csv'))
stopifnot(!any(c('DXDTOPF','DXDTRPF')%in%names(d)),nrow(d)==19151)
stopifnot(all(is.finite(d$WTMEC4YR)),all(d$WTMEC4YR>0),all(d$cycle%in%c('G','H')))
for(v in c('RIAGENDR','RIDEXMON'))stopifnot(all(na.omit(d[[v]])%in%1:2))
stopifnot(all(na.omit(d$RIDRETH3)%in%c(1,2,3,4,6,7)))
d$sex_f<-factor(d$RIAGENDR,levels=1:2);d$race_f<-factor(d$RIDRETH3,levels=c(1,2,3,4,6,7))
d$season_f<-factor(d$RIDEXMON,levels=1:2);d$cycle_f<-factor(d$cycle,levels=c('G','H'))
d$stratum_key<-interaction(d$cycle,d$SDMVSTRA,drop=TRUE);d$psu_key<-interaction(d$cycle,d$SDMVSTRA,d$SDMVPSU,drop=TRUE)
options(survey.lonely.psu='adjust');des<-svydesign(ids=~psu_key,strata=~stratum_key,weights=~WTMEC4YR,data=d,nest=TRUE)
age<-'ns(age_years_exam,knots=c(14.25,16.9166667),Boundary.knots=c(12,19.9166667))'
adj<-paste(age,'+sex_f+race_f+INDFMPIR+season_f+cycle_f+valid_days+mean_wake')
linear<-'quantity_z+intensity_gradient_z+M60_z'
rcs<-function(x,k){t<-function(z)pmax(z,0)^3;(t(x-k[1])-t(x-k[2])*(k[3]-k[1])/(k[3]-k[2])+t(x-k[3])*(k[2]-k[1])/(k[3]-k[2]))/(k[3]-k[1])^2}
wq<-function(x,w,p){o<-order(x);x<-x[o];w<-w[o];x[vapply(p,function(z)which(cumsum(w)/sum(w)>=z)[1],integer(1))]}
z<-complete.cases(d[,c('quantity_z','intensity_gradient_z','M60_z','TAIL_SHARE30_raw','DAY_SD_M60_raw')]);knots<-list()
for(v in c('quantity_z','intensity_gradient_z','M60_z')){knots[[v]]<-wq(d[[v]][z],d$WTMEC4YR[z],c(.1,.5,.9));stopifnot(length(unique(knots[[v]]))==3);d[[paste0(v,'_curve')]]<-rcs(d[[v]],knots[[v]])}
flex<-paste(linear,'+quantity_z_curve+intensity_gradient_z_curve+M60_z_curve');rows<-list();i<-0
req<-c('quantity_z','intensity_gradient_z','M60_z','TAIL_SHARE30_raw','DAY_SD_M60_raw','valid_days','mean_wake','age_years_exam','sex_f','race_f','INDFMPIR','season_f','cycle_f')
for(dom in c('domain_total_fat_complete_case','domain_trunk_fat_complete_case')){
 keep<-d[[dom]]%in%TRUE & complete.cases(d[,req]);dat<-d[keep,];dd<-degf(des[keep,])
 for(shape in c('linear','flex'))for(mod in c('B','A','R','J','A_cycle','R_cycle')){
 extra<-switch(mod,B='',A='+TAIL_SHARE30_raw',R='+DAY_SD_M60_raw',J='+TAIL_SHARE30_raw+DAY_SD_M60_raw',A_cycle='+TAIL_SHARE30_raw+TAIL_SHARE30_raw:cycle_f',R_cycle='+DAY_SD_M60_raw+DAY_SD_M60_raw:cycle_f')
 x<-model.matrix(as.formula(paste('~',if(shape=='linear')linear else flex,'+',adj,extra)),dat);rank<-qr(x)$rank
 stopifnot(nrow(x)==nrow(dat),all(is.finite(x)),rank==ncol(x))
 i<-i+1;rows[[i]]<-data.frame(domain=dom,shape=shape,model=mod,n=nrow(x),columns=ncol(x),rank=rank,design_df=dd,residual_df=dd+1-rank,minimum10=dd+1-rank>=10)
 }
}
write.csv(do.call(rbind,rows),file.path(out,'model_df_ledger.csv'),row.names=FALSE)
write_json(list(knots=knots,survey=as.character(packageVersion('survey')),scope='pooled only, no outcome fit; domain names retained for P0 compatibility but flags now raw eligibility'),file.path(out,'df_provenance.json'),pretty=TRUE,auto_unbox=TRUE,digits=17)
cat('P1_DF_COMPLETE_NO_OUTCOME_FIT\n')
