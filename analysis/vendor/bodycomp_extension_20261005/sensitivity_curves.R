args<-commandArgs(TRUE);stage<-args[1];src<-'@CORE_STAGE@';bench<-'@STAGE_ROOT@/fpc_mims_benchmark_20260929'
source(file.path(bench,'benchmark_utils.R'));source(file.path(src,'scripts/covariate_utils.R'));options(survey.lonely.psu='adjust',warn=1);set.seed(20261005);data.table::setDTthreads(2)
obj<-readRDS(paste0('private_derived/stage',stage,'.rds'));f<-obj$f;full<-obj$full;C<-obj$C;ys<-if(stage=='A')c('fmi','almi')else c('logvat','ag');out<-paste0('results/stage',stage)
wq<-function(x,w,p){o<-order(x);approx(cumsum(w[o])/sum(w),x[o],xout=p,rule=2,ties='ordered')$y}
rcs<-function(x,k){t<-function(a)pmax(a,0)^3;(t(x-k[1])-t(x-k[2])*(k[3]-k[1])/(k[3]-k[2])+t(x-k[3])*(k[2]-k[1])/(k[3]-k[2]))/(k[3]-k[1])^2}
curves<-tests<-knotsout<-list();mico<-mijoint<-midiag<-list()
for(y in ys){valid<-f[[paste0('ok_',y)]]%in%TRUE;cc<-valid&f$main_covariates_complete_encoded%in%TRUE
 for(ex in c('daily_mims_z','peak60_mims_z')){ref<-f$exposure_eligible%in%TRUE;k<-wq(f[[ex]][ref],f$WTMEC4YR[ref],c(.1,.5,.9));support<-wq(f[[ex]][ref],f$WTMEC4YR[ref],c(.05,.95));dd<-full;dd$variables$rcs_nonlinear<-rcs(dd$variables[[ex]],k);ds<-dd[cc,];form<-as.formula(paste(y,'~',C,'+ daily_mims_z + peak60_mims_z + rcs_nonlinear'));m<-svyglm(form,ds);model_sample_guard(m,ds,y);stopifnot(m$df.residual>0,qr(model.matrix(m))$rank==ncol(model.matrix(m)))
  t<-as.data.table(wald_block(m,'rcs_nonlinear'));t[,`:=`(outcome=y,exposure=ex,n=nrow(ds$variables))];tests[[paste(y,ex)]]<-t;knotsout[[paste(y,ex)]]<-data.table(outcome=y,exposure=ex,knot10=k[1],knot50=k[2],knot90=k[3],support05=support[1],support95=support[2])
  # Exposure differences cancel all fixed covariates. Survey covariance includes linear–nonlinear covariance.
  x<-seq(support[1],support[2],length.out=151);D<-cbind(x-k[2],rcs(x,k)-rcs(k[2],k));b<-coef(m)[c(ex,'rcs_nonlinear')];V<-vcov(m)[c(ex,'rcs_nonlinear'),c(ex,'rcs_nonlinear')];est<-as.vector(D%*%b);se<-sqrt(rowSums((D%*%V)*D));curves[[paste(y,ex)]]<-data.table(outcome=y,exposure=ex,x=x,estimate=est,lower_95=est+qt(.025,m$df.residual)*se,upper_95=est+qt(.975,m$df.residual)*se,n=nrow(ds$variables),df=m$df.residual,reference=k[2])
 }
 # New outcome-compatible covariate MI; scan-invalid outcomes never enter the domain.
 idx<-which(valid);d<-as.data.frame(full$variables[idx,])
 # Use exactly frozen age basis from the already constructed C expression, with incomplete covariates omitted.
 af<-as.formula(paste('~',strsplit(C,' + race_f',fixed=TRUE)[[1]][1]));basis<-model.matrix(af,d)[,-1,drop=FALSE];colnames(basis)<-paste0('frozen_age_sex_basis',seq_len(ncol(basis)))
 z<-d[,c('INDFMPIR','household_education_f','race_f','season_f','cycle_f','SDMVSTRA','SDMVPSU','log_WTMEC4YR','daily_mims_z','peak60_mims_z',fpc_terms,y,'logheight','logfat'),drop=FALSE];z<-z[,!duplicated(names(z)),drop=FALSE];z$SDMVSTRA<-factor(z$SDMVSTRA);z$SDMVPSU<-factor(z$SDMVPSU);z<-cbind(z,basis)
 missing_vars<-names(z)[colSums(is.na(z))>0];stopifnot(all(missing_vars%in%c('INDFMPIR','household_education_f','logheight','logfat')))
 ini<-mice::mice(z,maxit=0,printFlag=FALSE,remove.collinear=FALSE,remove.constant=FALSE);method<-ini$method;method[]<-'';for(v in missing_vars)method[v]<-if(is.factor(z[[v]]))'polyreg'else'pmm'
 stopifnot(method[y]=='',all(is.finite(z[[y]])));pred<-ini$predictorMatrix;diag(pred)<-0
 imp<-mice::mice(z,m=40,maxit=20,method=method,predictorMatrix=pred,seed=20261005,printFlag=FALSE,remove.collinear=FALSE,remove.constant=FALSE)
 saveRDS(imp,paste0('private_derived/mi_',y,'.rds'));mods<-list(M2=list(),M4=list());if(stage=='B'){mods$M2C<-list();mods$M4C<-list()};checks<-list()
 for(i in 1:40){zi<-mice::complete(imp,i);di<-full;di$variables$INDFMPIR[idx]<-zi$INDFMPIR;di$variables$household_education_f[idx]<-factor(zi$household_education_f,levels=levels(full$variables$household_education_f));ds<-di[valid,];stopifnot(all(is.finite(ds$variables$INDFMPIR)),!anyNA(ds$variables$household_education_f),all(zi$INDFMPIR>=0&zi$INDFMPIR<=5))
  for(id in names(mods)){conditioned<-grepl('C$',id);dds<-if(conditioned)di[valid&f$ok_fmi%in%TRUE,]else ds;mid<-sub('C$','',id);m<-svyglm(benchmark_formula(y,if(conditioned)paste(C,'+ logfat + logheight')else C,mid),dds);g<-model_sample_guard(m,dds,y);dg<-diagnose_model(m,dds);stopifnot(m$df.residual>0,qr(model.matrix(m))$rank==ncol(model.matrix(m)),is.finite(dg$summary$condition),dg$summary$condition<1e10);mods[[id]][[i]]<-m;dg$summary[,`:=`(outcome=y,imputation=i,model=id,key_pass=g$key_identical)];checks[[paste(i,id)]]<-dg$summary}
 }
 for(id in names(mods)){mid<-sub('C$','',id);scenario<-if(grepl('C$',id))'conditioned_MI40'else'compatible_MI40';po<-pool_models(mods[[id]],if(mid=='M4')fpc_terms else c('daily_mims_z','peak60_mims_z'));po$coef[,`:=`(outcome=y,scenario=scenario,model=mid,n=nrow(model.frame(mods[[id]][[1]])))];mico[[paste(y,id)]]<-po$coef;po$joint[,`:=`(outcome=y,scenario=scenario,model=mid,n=nrow(model.frame(mods[[id]][[1]])))];mijoint[[paste(y,id)]]<-po$joint}
 fwrite(rbindlist(checks),file.path(out,paste0('mi_model_audit_',y,'.csv')))
 if(!is.null(imp$loggedEvents))fwrite(as.data.table(imp$loggedEvents),file.path(out,paste0('mi_events_',y,'.csv')))
 cm<-imp$chainMean;cs<-imp$chainVar;saveRDS(list(chain_mean=cm,chain_variance=cs),paste0('private_derived/mi_chains_',y,'.rds'))
 chain<-as.data.table(as.table(cm));setnames(chain,c('variable','iteration','imputation','chain_mean'));chain[,`:=`(iteration=as.integer(as.character(iteration)),imputation=as.integer(as.character(imputation)))];fwrite(chain,file.path(out,paste0('mi_chain_means_',y,'.csv')))
 midiag[[y]]<-data.table(outcome=y,n=length(idx),m=40,iterations=20,missing_PIR=sum(is.na(z$INDFMPIR)),missing_education=sum(is.na(z$household_education_f)),logged_events=if(is.null(imp$loggedEvents))0L else nrow(imp$loggedEvents))
}
fwrite(rbindlist(curves),file.path(out,'rcs_curves.csv'));fwrite(rbindlist(tests),file.path(out,'rcs_nonlinearity.csv'));fwrite(rbindlist(knotsout),file.path(out,'rcs_knots.csv'));fwrite(rbindlist(mico,fill=TRUE),file.path(out,'mi_coefficients.csv'));fwrite(rbindlist(mijoint,fill=TRUE),file.path(out,'mi_joint_tests.csv'));fwrite(rbindlist(midiag),file.path(out,'mi_diagnostics.csv'))
