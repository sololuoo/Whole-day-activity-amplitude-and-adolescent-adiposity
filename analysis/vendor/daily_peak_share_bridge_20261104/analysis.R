suppressPackageStartupMessages({library(data.table);library(survey);library(splines);library(jsonlite)})
options(survey.lonely.psu='adjust',survey.adjust.domain.lonely=FALSE,warn=1)
setDTthreads(2);set.seed(20261104)
dir.create('results',showWarnings=FALSE);dir.create('private_derived',showWarnings=FALSE,mode='0700')
if(file.exists('results/PRIMARY_COMPLETE.json'))stop('Existing completed results preserved')
inputs<-c(body='@STAGE_ROOT@/bodycomp_extension_20261005/private_derived/stageA.rds',
 share='@SHARE30_FRAME@',
 benchmark='@STAGE_ROOT@/fpc_mims_benchmark_20260929/private_derived/benchmark_model_objects.rds')
sha<-function(p)strsplit(system2('sha256sum',shQuote(p),stdout=TRUE),'[[:space:]]+')[[1]][1]
hash0<-vapply(inputs,sha,character(1));fwrite(data.table(path=inputs,sha256=hash0),'results/input_hashes_before.csv')
a<-readRDS(inputs['body']);b<-readRDS(inputs['share']);prior<-readRDS(inputs['benchmark'])
f<-as.data.frame(a$full$variables);C<-a$C
key<-function(d)paste(d$cycle,d$SEQN)
stopifnot(nrow(f)==19151,!anyDuplicated(key(f)),!anyDuplicated(key(b)),setequal(key(f),key(b)))
ix<-match(key(f),key(b));b<-b[ix,];stopifnot(identical(key(f),key(b)))
for(v in c('SDMVSTRA','SDMVPSU','RIDRETH3'))stopifnot(identical(as.numeric(f[[v]]),as.numeric(b[[v]])))
# Historical CSV round trip differs only in the last floating-point bit.
stopifnot(isTRUE(all.equal(as.numeric(f$WTMEC4YR),as.numeric(b$WTMEC4YR),tolerance=1e-12)))
stopifnot(all(f$valid_days[f$exposure_eligible]==b$valid_days[f$exposure_eligible]))
f$share<-b$TAIL_SHARE30_raw;f$mean_wake<-b$mean_wake
ys<-c(total_fat='DXDTOPF',trunk_fat='DXDTRPF',fmi='fmi',almi='almi')
valid<-list(total_fat=f$domain_total_fat%in%TRUE,trunk_fat=f$domain_trunk_fat%in%TRUE,fmi=f$ok_fmi%in%TRUE,almi=f$ok_almi%in%TRUE)
make<-function(d)svydesign(ids=~SDMVPSU,strata=~SDMVSTRA,weights=~WTMEC4YR,nest=TRUE,data=d)
replications<-list()
for(nm in names(ys)){
 mask<-valid[[nm]]&f$main_covariates_complete_encoded%in%TRUE
 m<-svyglm(as.formula(paste(ys[nm],'~',C,'+daily_mims_z+peak60_mims_z')),make(f)[mask,],na.action=na.fail)
 old<-if(nm%in%c('fmi','almi'))a$models[[paste(nm,'primary')]][['M2']]else prior[[paste('complete_case',nm)]][['M2']]
 stopifnot(setequal(names(coef(m)),names(coef(old))))
 nms<-names(coef(old));delta<-max(abs(coef(m)[nms]-coef(old)),abs(vcov(m)[nms,nms]-vcov(old)))
 stopifnot(delta<1e-8);replications[[nm]]<-data.table(outcome=nm,n=sum(mask),max_coef_cov_difference=delta)
}
fwrite(rbindlist(replications),'results/frozen_model_replication.csv');rm(prior,b,a)
ref<-f$exposure_eligible%in%TRUE&is.finite(f$daily_mims)&is.finite(f$peak60_mims)&is.finite(f$share)
stopifnot(sum(ref)>0,all(f$share[ref]>=0&f$share[ref]<=1),all(is.finite(f$mean_wake[ref])),all(is.finite(f$valid_days[ref])))
wq<-function(x,w,p){o<-order(x);approx(cumsum(w[o])/sum(w),x[o],xout=p,rule=2,ties='ordered')$y}
metrics<-c(D='daily_mims',P='peak60_mims',S='share',Dn='daily_std1440');norm<-list()
for(n in names(metrics)){
 x<-f[[metrics[n]]];mu<-weighted.mean(x[ref],f$WTMEC4YR[ref]);sd<-sqrt(weighted.mean((x[ref]-mu)^2,f$WTMEC4YR[ref]));stopifnot(sd>0)
 f[[n]]<-(x-mu)/sd;qs<-wq(x[ref],f$WTMEC4YR[ref],c(.05,.1,.25,.5,.75,.9,.95))
 norm[[n]]<-data.table(term=n,source=metrics[n],n=sum(ref),mean=mu,sd=sd,q05=qs[1],q10=qs[2],q25=qs[3],q50=qs[4],q75=qs[5],q90=qs[6],q95=qs[7])
}
norm<-rbindlist(norm);fwrite(norm,'results/standardization.csv')
rcs<-function(x,k){h<-function(v)pmax(v,0)^3;(h(x-k[1])-h(x-k[2])*(k[3]-k[1])/(k[3]-k[2])+h(x-k[3])*(k[2]-k[1])/(k[3]-k[2]))/(k[3]-k[1])^2}
knots<-list();for(v in c('D','P','S')){knots[[v]]<-wq(f[[v]][ref],f$WTMEC4YR[ref],c(.1,.5,.9));stopifnot(all(diff(knots[[v]])>0));f[[paste0(v,'curve')]]<-rcs(f[[v]],knots[[v]])}
covnames<-all.vars(as.formula(paste('~',C)));cc<-complete.cases(f[,covnames])
stopifnot(identical(cc,f$main_covariates_complete_encoded%in%TRUE))
masks<-lapply(valid,function(v)v&ref&cc);allcommon<-Reduce('&',masks)
des<-make(f);stopifnot(degf(des)==32)
flow<-rbindlist(lapply(names(ys),function(nm)data.table(outcome=nm,exposure_original=sum(f$exposure_eligible),three_metric_n=sum(ref),outcome_valid=sum(valid[[nm]]&ref),cc_n=sum(masks[[nm]]),all4_common_n=sum(allcommon),missing_covariates=sum(valid[[nm]]&ref&!cc),excluded_missing_share=sum(valid[[nm]]&f$exposure_eligible&!is.finite(f$share)))))
fwrite(flow,'results/sample_flow.csv')
sets<-list(C=character(),D='D',P='P',S='S',DP=c('D','P'),DS=c('D','S'),PS=c('P','S'),DPS=c('D','P','S'))
form<-function(y,id,scenario){ts<-sets[[id]];if(scenario=='wear_normalized')ts[ts=='D']<-'Dn'
 extra<-if(scenario=='opportunity')c('mean_wake','valid_days')else character()
 if(scenario=='flex_DP'){nl<-intersect(ts,c('D','P'));if(length(nl))extra<-c(extra,paste0(nl,'curve'))}
 as.formula(paste(y,'~',paste(c(C,ts,extra),collapse='+')))}
co<-fits<-tests<-models<-diag<-list();counter<-0
extract<-function(m,nm,scenario,id){
 X<-model.matrix(m);dd<-m$survey.design;w<-weights(dd);y<-model.response(model.frame(m));B<-coef(m);r<-as.numeric(y-X%*%B);V<-vcov(m);se<-sqrt(diag(V));df<-m$df.residual
 stopifnot(nrow(X)==nrow(dd$variables),qr(X)$rank==ncol(X),df>0,all(is.finite(B)),all(is.finite(V)))
 z<-data.table(outcome=nm,scenario=scenario,model=id,term=names(B),estimate=as.numeric(B),se=se,lower_95=B+qt(.025,df)*se,upper_95=B+qt(.975,df)*se,p_raw=2*pt(abs(B/se),df,lower.tail=FALSE),n=length(y),df=df)
 co[[paste(nm,scenario,id)]]<<-z
 Z<-X[,colnames(X)!='(Intercept)',drop=FALSE];Z<-sweep(Z,2,colSums(Z*w)/sum(w),'-');zs<-sqrt(colSums(Z^2*w)/sum(w));Z<-sweep(Z[,zs>0,drop=FALSE],2,zs[zs>0],'/');condition<-kappa(Z*sqrt(w/sum(w)),exact=TRUE)
 fits[[paste(nm,scenario,id)]]<<-data.table(outcome=nm,scenario=scenario,model=id,n=length(y),design_df=degf(dd),rank=ncol(X),residual_df=df,weighted_condition=condition,r2=1-sum(w*r^2)/sum(w*(y-weighted.mean(y,w))^2),rmse=sqrt(weighted.mean(r^2,w)))
 if(id=='DPS'){
  zi<-copy(z[term%in%c('D','Dn','P','S')]);zi[,`:=`(comparison=paste0(term,'_given_other_two'),df_num=1L)]
  if(scenario=='flex_DP')for(v in c('D','P')){rr<-regTermTest(m,reformulate(c(v,paste0(v,'curve'))));zi[term==v,`:=`(estimate=NA_real_,se=NA_real_,lower_95=NA_real_,upper_95=NA_real_,p_raw=as.numeric(rr$p),df_num=2L,comparison=paste0(v,'_linear_and_curve_given_other_two'))]}
  tests[[paste(nm,scenario)]]<<-zi
  for(v in intersect(c('D','Dn','P','S'),colnames(X))){q<-lm.wfit(X[,setdiff(colnames(X),v),drop=FALSE],X[,v],w);remaining<-sum(w*q$residuals^2)/sum(w*(X[,v]-weighted.mean(X[,v],w))^2);diag[[paste(nm,scenario,v)]]<<-data.table(outcome=nm,scenario=scenario,term=v,remaining_fraction=remaining,vif=1/remaining)}
 }
}
for(nm in names(ys))for(sc in c('primary','all4_common','opportunity','wear_normalized','flex_DP')){
 mask<-if(sc=='all4_common')allcommon else masks[[nm]];ds<-des[mask,];rowids<-rownames(ds$variables)
 for(id in names(sets)){m<-svyglm(form(ys[nm],id,sc),ds,na.action=na.fail);stopifnot(identical(rownames(model.frame(m)),rowids));extract(m,nm,sc,id);models[[paste(nm,sc,id)]]<-m;counter<-counter+1}
 cat('FINISHED',nm,sc,'n',sum(mask),'\n')
}
tt<-rbindlist(tests);tt[,p_holm12:=p.adjust(p_raw,'holm'),by=scenario];fwrite(tt,'results/increment_tests.csv')
allco<-rbindlist(co);fwrite(allco,'results/all_coefficients.csv')
scaled<-list();for(v in c('D','P','S','Dn'))for(sc in c('IQR',if(v=='S')'per_0.01'else'per_native_unit')){z<-copy(allco[term==v&scenario!='flex_DP']);fac<-if(sc=='IQR')norm[term==v,(q75-q25)/sd]else if(sc=='per_0.01').01/norm[term==v,sd]else 1/norm[term==v,sd];for(col in c('estimate','se','lower_95','upper_95'))z[,(col):=get(col)*fac];z[,scale:=sc];scaled[[paste(v,sc)]]<-z};fwrite(rbindlist(scaled),'results/rescaled_coefficients.csv')
ft<-rbindlist(fits);fwrite(ft,'results/model_fit.csv');fwrite(rbindlist(diag),'results/collinearity.csv')
changes<-rbindlist(lapply(split(ft,interaction(ft$outcome,ft$scenario)),function(g){full<-g[model=='DPS'];rbindlist(lapply(c('DP','DS','PS'),function(id)data.table(outcome=full$outcome,scenario=full$scenario,reference=id,candidate='DPS',delta_r2=full$r2-g[model==id,r2],delta_rmse=full$rmse-g[model==id,rmse])))}));fwrite(changes,'results/within_sample_increment.csv')
corrows<-list();for(nm in c('exposure',names(ys))){mask<-if(nm=='exposure')ref else masks[[nm]];X<-as.matrix(f[mask,c('D','P','S')]);w<-f$WTMEC4YR[mask];X<-sweep(X,2,colSums(X*w)/sum(w),'-');R<-cov2cor(crossprod(X*w,X)/sum(w));corrows[[nm]]<-as.data.table(as.table(R))[,.(sample=nm,term1=V1,term2=V2,correlation=N)]};fwrite(rbindlist(corrows),'results/exposure_correlations.csv')
# Fixed additional questions: S curve, S cycle interaction, allometry, PSU influence.
curves<-ct<-inter<-allom<-influence<-list()
for(nm in names(ys)){
 ds<-des[masks[[nm]],];m<-svyglm(update(form(ys[nm],'DPS','primary'),.~.+Scurve),ds,na.action=na.fail)
 stopifnot(qr(model.matrix(m))$rank==ncol(model.matrix(m)),m$df.residual>0)
 for(type in c('overall','nonlinear')){tr<-if(type=='overall')c('S','Scurve')else'Scurve';rr<-regTermTest(m,reformulate(tr));ct[[paste(nm,type)]]<-data.table(outcome=nm,test=type,F=as.numeric(rr$Ftest),df_num=rr$df,df_den=rr$ddf,p_raw=as.numeric(rr$p))}
 xr<-seq(norm[term=='S',q05],norm[term=='S',q95],length.out=151);xz<-(xr-norm[term=='S',mean])/norm[term=='S',sd];med<-(norm[term=='S',q50]-norm[term=='S',mean])/norm[term=='S',sd]
 L<-cbind(xz-med,rcs(xz,knots$S)-rcs(med,knots$S));V<-vcov(m)[c('S','Scurve'),c('S','Scurve')];est<-as.vector(L%*%coef(m)[c('S','Scurve')]);se<-sqrt(rowSums((L%*%V)*L));curves[[nm]]<-data.table(outcome=nm,share=xr,estimate=est,lower_95=est+qt(.025,m$df.residual)*se,upper_95=est+qt(.975,m$df.residual)*se,n=nrow(ds$variables),df=m$df.residual,reference=norm[term=='S',q50])
 im<-svyglm(update(form(ys[nm],'DPS','primary'),.~.+S:cycle_f),ds,na.action=na.fail);it<-grep('S:cycle_f|cycle_f.*:S',names(coef(im)),value=TRUE);stopifnot(length(it)==1);bb<-coef(im)[it];ss<-sqrt(vcov(im)[it,it]);inter[[nm]]<-data.table(outcome=nm,term=it,estimate=bb,lower_95=bb+qt(.025,im$df.residual)*ss,upper_95=bb+qt(.975,im$df.residual)*ss,p_raw=2*pt(abs(bb/ss),im$df.residual,lower.tail=FALSE),df=im$df.residual)
 if(nm%in%c('fmi','almi')){yy<-if(nm=='fmi')'logfat'else'logalm';mm<-svyglm(update(form(yy,'DPS','primary'),.~.+logheight),ds,na.action=na.fail);bb<-coef(mm);ss<-sqrt(diag(vcov(mm)));allom[[nm]]<-data.table(outcome=nm,term=names(bb),estimate=bb,lower_95=bb+qt(.025,mm$df.residual)*ss,upper_95=bb+qt(.975,mm$df.residual)*ss,p_raw=2*pt(abs(bb/ss),mm$df.residual,lower.tail=FALSE),df=mm$df.residual)}
 m<-models[[paste(nm,'primary','DPS')]];X<-model.matrix(m);y<-model.response(model.frame(m));w<-weights(ds);psu<-interaction(ds$variables$SDMVSTRA,ds$variables$SDMVPSU,drop=TRUE)
 for(k in levels(psu)){keep<-psu!=k;fit<-lm.wfit(X[keep,,drop=FALSE],y[keep],w[keep]);stopifnot(fit$rank==ncol(X));influence[[paste(nm,k)]]<-data.table(outcome=nm,excluded_psu=k,term=c('D','P','S'),estimate=fit$coefficients[c('D','P','S')])}
}
ct<-rbindlist(ct);ct[,p_holm4:=p.adjust(p_raw,'holm'),by=test];fwrite(ct,'results/share_RCS_tests.csv');fwrite(rbindlist(curves),'results/share_RCS_curves.csv');inter<-rbindlist(inter);inter[,p_holm4:=p.adjust(p_raw,'holm')];fwrite(inter,'results/share_cycle_interactions.csv');fwrite(rbindlist(allom),'results/allometric_coefficients.csv');fwrite(rbindlist(influence),'results/delete_PSU_coefficients.csv')
# Narrow frame retains no unneeded raw fields; models and IDs remain server-only.
needed<-unique(c('cycle','SEQN','SDMVPSU','SDMVSTRA','WTMEC4YR','log_WTMEC4YR',covnames,unname(ys),'D','P','S','Dn','Dcurve','Pcurve','Scurve','mean_wake','valid_days','share','logfat','logalm','logheight'))
saveRDS(list(f=f[,needed],C=C,masks=masks,valid=valid,ref=ref,allcommon=allcommon,norm=norm,knots=knots,ys=ys,sets=sets), 'private_derived/frame.rds')
saveRDS(models,'private_derived/models.rds');stopifnot(identical(hash0,vapply(inputs,sha,character(1))))
fwrite(data.table(path=inputs,sha256=vapply(inputs,sha,character(1))),'results/input_hashes_after.csv');capture.output(sessionInfo(),file='results/sessionInfo.txt')
write_json(list(completed=TRUE,models=counter,three_metric_exposure_n=sum(ref),all4_common_n=sum(allcommon),input_hashes_unchanged=TRUE,statistical_significance_not_a_progression_criterion=TRUE),'results/PRIMARY_COMPLETE.json',pretty=TRUE,auto_unbox=TRUE)
