suppressPackageStartupMessages({library(survey);library(data.table);library(jsonlite)})
options(survey.lonely.psu='adjust',survey.adjust.domain.lonely=FALSE,warn=1)
setDTthreads(1)
input <- Sys.getenv('NHANES_REBUILT_FRAME')
sha <- function(p) strsplit(system2('sha256sum',shQuote(p),stdout=TRUE),'[[:space:]]+')[[1]][1]
hash0 <- sha(input)
if(file.exists('TABLE1_COMPLETE.json'))stop('Preserve existing completed output')
obj <- readRDS(input); f <- as.data.frame(obj$f)
stopifnot(nrow(f)==19151,!anyDuplicated(paste(f$cycle,f$SEQN)),sum(obj$ref)==1810)
for(v in c('D','P')){
  nn <- as.data.frame(obj$norm); nr <- nn[nn$term==v,]
  stopifnot(nrow(nr)==1)
  f[[if(v=='D')'daily_mims'else'peak60_mims']] <- f[[v]]*nr$sd+nr$mean
}
domains <- c(list(exposure_1810=obj$ref),setNames(obj$masks,paste0(names(obj$masks),'_CC')),list(all4_common=obj$allcommon))
expected <- c(exposure_1810=1810,total_fat_CC=1483,trunk_fat_CC=1517,fmi_CC=1481,almi_CC=1488,all4_common=1460)
stopifnot(identical(as.integer(vapply(domains,sum,integer(1))),as.integer(expected)))
for(d in domains)stopifnot(!anyNA(d),all(!d|obj$ref))
continuous <- c(age_years_exam='Age, years',INDFMPIR='Family income-to-poverty ratio',daily_mims='Daily MIMS, units/day',peak60_mims='Peak-60 MIMS, units/min',share='SHARE30, fraction',valid_days='Valid accelerometer days',mean_wake='Eligible awake minutes/day',DXDTOPF='Total body fat, %',DXDTRPF='Trunk fat, %',fmi='Fat mass index, kg/m2',almi='Appendicular lean mass index, kg/m2')
categorical <- c(sex_f='Sex',race_f='Race and ethnicity',household_education_f='Household education',season_f='Examination season',cycle_f='NHANES cycle')
stopifnot(all(c(names(continuous),names(categorical))%in%names(f)))
des <- svydesign(ids=~SDMVPSU,strata=~SDMVSTRA,weights=~WTMEC4YR,nest=TRUE,data=f)
stopifnot(degf(des)==32,all(is.finite(f$WTMEC4YR)),all(f$WTMEC4YR>0))
outcome_valid <- setNames(obj$valid,unname(obj$ys))
manual_check <- function(x,mask){
  ok <- mask & is.finite(x)
  w <- f$WTMEC4YR; mu <- sum(w[ok]*x[ok])/sum(w[ok])
  linear <- numeric(nrow(f));linear[ok]<-w[ok]*(x[ok]-mu)/sum(w[ok])
  # Independent ratio-linearization variance: retain all original design PSUs.
  units <- aggregate(linear,list(stratum=f$SDMVSTRA,psu=f$SDMVPSU),sum)
  vv <- sum(vapply(split(units$x,units$stratum),function(z){m<-length(z);stopifnot(m>1);m/(m-1)*sum((z-mean(z))^2)},numeric(1)))
  c(estimate=mu,se=sqrt(vv))
}
rows <- list();checks<-list();i<-0
append_stat <- function(variable,label,level,x,domain_name,domain,eligibility){
  ok<-domain&eligibility&is.finite(x);stopifnot(sum(ok)>0)
  dd<-des;dd$variables$table1_value<-x
  fit<-svymean(~table1_value,dd[ok,],na.rm=FALSE)
  est<-as.numeric(coef(fit));se<-as.numeric(SE(fit));man<-manual_check(x,ok)
  stopifnot(abs(est-man['estimate'])<1e-9,abs(se-man['se'])<1e-9)
  iscat<-nzchar(level);mult<-if(iscat)100 else 1
  nlevel<-if(iscat)sum(x[ok]==1)else NA_integer_
  i<<-i+1L
  rows[[i]]<<-data.frame(domain=domain_name,domain_n=sum(domain),variable=variable,label=label,level=level,statistic=if(iscat)'weighted_percent'else'weighted_mean',n_available=sum(ok),n_not_available=sum(domain)-sum(ok),n_level=nlevel,estimate=est*mult,se=se*mult,weighted_denominator=sum(f$WTMEC4YR[ok]),mean_manual=man['estimate']*mult,se_manual=man['se']*mult,stringsAsFactors=FALSE,row.names=NULL)
  checks[[i]]<<-data.frame(domain=domain_name,variable=variable,level=level,estimate_abs_difference=abs(est-man['estimate']),se_abs_difference=abs(se-man['se']))
}
for(dn in names(domains)){
  d<-domains[[dn]]
  for(v in names(continuous)){
    eligible<-if(v%in%names(outcome_valid))outcome_valid[[v]]else rep(TRUE,nrow(f))
    append_stat(v,continuous[v],'',as.numeric(f[[v]]),dn,d,eligible)
  }
  for(v in names(categorical)){
    lev<-levels(f[[v]]);if(is.null(lev))lev<-sort(unique(as.character(f[[v]][!is.na(f[[v]])])))
    for(l in lev){x<-ifelse(is.na(f[[v]]),NA_real_,as.numeric(as.character(f[[v]])==l));append_stat(v,categorical[v],l,x,dn,d,rep(TRUE,nrow(f)))}
  }
}
tab<-rbindlist(rows);chk<-rbindlist(checks)
stopifnot(all(tab$n_available<=tab$domain_n),all(tab$n_available+tab$n_not_available==tab$domain_n))
catcheck<-tab[statistic=='weighted_percent',.(sum_pct=sum(estimate),sum_n=sum(n_level),n_available=unique(n_available)),by=.(domain,variable)]
stopifnot(all(abs(catcheck$sum_pct-100)<1e-8),all(catcheck$sum_n==catcheck$n_available))
fwrite(tab,'table1_tidy.csv');fwrite(chk,'independent_numeric_checks.csv');fwrite(catcheck,'category_sum_checks.csv')
tab[,row_label:=ifelse(level=='',label,paste0(label,': ',level))]
tab[,display:=ifelse(statistic=='weighted_mean',sprintf('%.2f (%.2f)',estimate,se),sprintf('%d (%.1f)',n_level,estimate))]
tab[variable=='share',display:=sprintf('%.4f (%.4f)',estimate,se)]
tab[variable=='daily_mims',row_label:='Daily MIMS, daily sum']
tab[variable=='peak60_mims',row_label:='Peak-60 MIMS, minute-level mean']
wide<-dcast(tab,row_label+variable+level+statistic~domain,value.var='display')
ord<-unique(tab[domain=='exposure_1810',row_label]);wide<-wide[match(ord,row_label)]
setcolorder(wide,c('row_label','variable','level','statistic',names(domains)))
fwrite(wide,'table1_formatted_all_domains.csv')
main<-wide[,c('row_label',names(expected)[1:5]),with=FALSE]
fwrite(main,'Table1_main.csv')
denom<-unique(tab[,.(domain,variable,label,n_available,n_not_available,weighted_denominator)])
fwrite(denom,'TableS1_variable_denominators.csv')
fwrite(data.table(domain=names(domains),n=as.integer(expected),design_df=sapply(domains,function(d)degf(des[d,]))),'sample_domains.csv')
metadata<-list(input=input,input_sha256_before=hash0,input_sha256_after=sha(input),full_MEC_n=nrow(f),full_design_df=degf(des),formula=deparse(des$call),categorical_levels=lapply(f[names(categorical)],levels),scale=as.data.frame(obj$norm),date='2026-11-06',no_individual_data_exported=TRUE,method='survey svymean on full MEC design restricted by recorded domain masks; SE cross-checked via independent full-frame stratified PSU ratio linearization')
stopifnot(identical(hash0,metadata$input_sha256_after))
write_json(metadata,'provenance.json',auto_unbox=TRUE,pretty=TRUE,na='null')
capture.output(sessionInfo(),file='sessionInfo.txt')
write_json(list(status='PASS',domains=as.list(expected),summary_cells=nrow(tab),max_estimate_difference=max(chk$estimate_abs_difference),max_se_difference=max(chk$se_abs_difference),source_hash_unchanged=TRUE,rows_main=nrow(main),individual_level_export=FALSE),'TABLE1_COMPLETE.json',auto_unbox=TRUE,pretty=TRUE)
cat('PASS',nrow(tab),'summary cells;',nrow(main),'rows\n')
