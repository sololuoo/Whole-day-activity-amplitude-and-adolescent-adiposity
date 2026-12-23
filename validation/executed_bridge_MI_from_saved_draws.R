stopifnot(dir.exists(Sys.getenv("NHANES_FROZEN_BRIDGE_DRAWS")))
suppressPackageStartupMessages({library(survey);library(splines);library(data.table);library(mice);library(jsonlite)})
options(survey.lonely.psu='adjust',survey.adjust.domain.lonely=FALSE,warn=1);setDTthreads(2)
o<-readRDS('private_derived/frame.rds');f<-o$f;C<-o$C
dir.create('results/mi',showWarnings=FALSE)
make<-function(d)svydesign(ids=~SDMVPSU,strata=~SDMVSTRA,weights=~WTMEC4YR,nest=TRUE,data=d)
pool<-function(mods){Q<-do.call(rbind,lapply(mods,coef));M<-nrow(Q);U<-Reduce('+',lapply(mods,vcov))/M;B<-cov(Q);T<-U+(1+1/M)*B;q<-colMeans(Q);v0<-min(vapply(mods,function(m)m$df.residual,numeric(1)));r<-(1+1/M)*diag(B)/diag(U);lambda<-(1+1/M)*diag(B)/diag(T);tmp<-(1-lambda)*(1+v0)*v0;df<-(M-1)*tmp/((v0+3)*(M-1)+lambda^2*tmp);se<-sqrt(diag(T));list(table=data.table(term=names(q),estimate=q,se=se,lower_95=q+qt(.025,df)*se,upper_95=q+qt(.975,df)*se,p_raw=2*pt(abs(q/se),df,lower.tail=FALSE),df=df,lambda=lambda,missing_information=(r+2/(df+3))/(r+1)),Q=Q,U=U,B=B,T=T)}
for(j in seq_along(o$ys)){
 nm<-names(o$ys)[j];y<-o$ys[j];od<-file.path('results/mi',nm);if(file.exists(file.path(od,'COMPLETE.json'))){cat('Retaining completed',nm,'\n');next};dir.create(od,showWarnings=FALSE)
 mask<-o$valid[[nm]]&o$ref;idx<-which(mask);d<-f[idx,]
 ageform<-as.formula(paste('~',strsplit(C,' + race_f',fixed=TRUE)[[1]][1]));basis<-model.matrix(ageform,d)[,-1,drop=FALSE];colnames(basis)<-paste0('age_sex_',seq_len(ncol(basis)))
 z<-d[,c('INDFMPIR','household_education_f','race_f','season_f','cycle_f','SDMVSTRA','SDMVPSU','log_WTMEC4YR','D','P','S',y),drop=FALSE]
 z$SDMVSTRA<-factor(z$SDMVSTRA);z$SDMVPSU<-factor(z$SDMVPSU);z<-cbind(z,basis)
 stopifnot(all(names(z)[colSums(is.na(z))>0]%in%c('INDFMPIR','household_education_f')))
 ini<-mice(z,maxit=0,printFlag=FALSE,remove.constant=FALSE,remove.collinear=FALSE);method<-ini$method;method[]<-'';method['INDFMPIR']<-'pmm';method['household_education_f']<-'polyreg';pred<-ini$predictorMatrix;pred[,'cycle_f']<-0
 imp<-readRDS(file.path(Sys.getenv("NHANES_FROZEN_BRIDGE_DRAWS"),paste0('MI_',nm,'.rds')));stopifnot(isTRUE(all.equal(imp$data,z,check.attributes=FALSE)),imp$m==40L,imp$iteration==20L)
 saveRDS(imp,paste0('private_derived/MI_',nm,'.rds'));mods<-setNames(lapply(c('DP','DS','PS','DPS'),function(x)list()),c('DP','DS','PS','DPS'));audit<-list()
 for(i in 1:40){zz<-complete(imp,i);stopifnot(all(is.finite(zz$INDFMPIR)),all(zz$INDFMPIR>=0&zz$INDFMPIR<=5),!anyNA(zz$household_education_f));for(v in c('D','P','S',y))stopifnot(identical(as.numeric(zz[[v]]),as.numeric(z[[v]])))
  dd<-f;dd$INDFMPIR[idx]<-zz$INDFMPIR;dd$household_education_f[idx]<-factor(zz$household_education_f,levels=levels(f$household_education_f));stopifnot(!anyNA(dd$household_education_f[idx]));ds<-make(dd)[mask,]
  for(id in names(mods)){m<-svyglm(as.formula(paste(y,'~',paste(c(C,o$sets[[id]]),collapse='+'))),ds,na.action=na.fail);stopifnot(nrow(model.frame(m))==length(idx),qr(model.matrix(m))$rank==ncol(model.matrix(m)),m$df.residual>0,all(is.finite(coef(m))),all(is.finite(vcov(m))))
   mods[[id]][[i]]<-m;audit[[paste(i,id)]]<-data.table(outcome=nm,model=id,imputation=i,n=length(idx),df=m$df.residual,rank=ncol(model.matrix(m)))
  }
 }
 tables<-list();poolout<-list();for(id in names(mods)){stopifnot(length(mods[[id]])==40);p<-pool(mods[[id]]);p$table[,`:=`(outcome=nm,model=id,n=length(idx),m=40)];tables[[id]]<-p$table;poolout[[id]]<-p}
 fwrite(rbindlist(tables),file.path(od,'coefficients.csv'));fwrite(rbindlist(audit),file.path(od,'model_audit.csv'));saveRDS(poolout,paste0('private_derived/MI_pool_',nm,'.rds'))
 if(!is.null(imp$loggedEvents))fwrite(as.data.table(imp$loggedEvents),file.path(od,'logged_events.csv'))
 chain<-as.data.table(as.table(imp$chainMean));setnames(chain,c('variable','iteration','imputation','mean'));fwrite(chain,file.path(od,'chain_means.csv'))
 chainvar<-as.data.table(as.table(imp$chainVar));setnames(chainvar,c('variable','iteration','imputation','variance'));fwrite(chainvar,file.path(od,'chain_variances.csv'))
 write_json(list(completed=TRUE,outcome=nm,n=length(idx),m=40,maxit=20,imputed_variables=c('INDFMPIR','household_education_f'),approximate_small_design_inference=TRUE),file.path(od,'COMPLETE.json'),auto_unbox=TRUE)
 cat('MI_COMPLETE',nm,'n',length(idx),'\n');rm(imp,mods);gc()
}
all<-rbindlist(lapply(names(o$ys),function(nm)fread(file.path('results/mi',nm,'coefficients.csv'))));all[,p_holm12:=NA_real_];all[model=='DPS'&term%in%c('D','P','S'),p_holm12:=p.adjust(p_raw,'holm')];fwrite(all,'results/MI_coefficients.csv')
write_json(list(completed=TRUE,domains=4,m=40,iterations=20),'results/MI_COMPLETE.json',auto_unbox=TRUE)

