# Independent numeric verification: no production helper or svyglm calls.
suppressPackageStartupMessages({library(splines);library(jsonlite);library(survey)})
obj<-readRDS('private_derived/frame.rds');models<-readRDS('private_derived/models.rds')
f<-obj$f;stopifnot(nrow(f)==19151,!anyDuplicated(paste(f$cycle,f$SEQN)))
cr<-read.csv('results/all_coefficients.csv',check.names=FALSE)
ft<-read.csv('results/model_fit.csv',check.names=FALSE)
tt<-read.csv('results/increment_tests.csv',check.names=FALSE)
scenarios<-c('primary','all4_common','opportunity','wear_normalized','flex_DP')
sets<-list(C=character(),D='D',P='P',S='S',DP=c('D','P'),DS=c('D','S'),PS=c('P','S'),DPS=c('D','P','S'))
ys<-c(total_fat='DXDTOPF',trunk_fat='DXDTRPF',fmi='fmi',almi='almi')
Cind<-'ns(age_years_exam,knots=c(14.25,16.9166667),Boundary.knots=c(12,19.9166667))*sex_f + race_f + INDFMPIR + household_education_f + season_f + cycle_f'
cv<-all.vars(as.formula(paste('~',Cind)))
cc<-complete.cases(f[,cv]);ref<-is.finite(f$D)&is.finite(f$P)&is.finite(f$S)
# Source reference mask contains original eligibility; retain it explicitly.
ref<-ref&obj$ref
masks<-lapply(obj$valid,function(x)x&ref&cc)
common<-Reduce('&',masks)
stopifnot(identical(common,obj$allcommon))
for(nm in names(masks))stopifnot(identical(masks[[nm]],obj$masks[[nm]]))
full_strata<-as.character(f$SDMVSTRA)
full_psu<-paste(f$SDMVSTRA,f$SDMVPSU,sep=':')
stopifnot(length(unique(full_psu))-length(unique(full_strata))==32)
mx<-function(x)if(length(x))max(abs(x))else 0
maxima<-c(matrix=0,coefficient=0,covariance=0,se=0,ci=0,p=0,holm=0,fit=0)
comparisons<-list();computed_tests<-list()
near<-function(x,y,label,tol=2e-6){
 stopifnot(length(x)==length(y),all(is.finite(x)),all(is.finite(y)))
 d<-mx(x-y);if(d>tol*(1+mx(y)))stop(paste('NUMERIC_MISMATCH',label,format(d,digits=16)))
 d
}
independent_holm<-function(p){o<-order(p);a<-pmin(1,cummax(p[o]*(length(p)-seq_along(p)+1)));z<-numeric(length(p));z[o]<-a;z}
normal_and_variance<-function(X,y,w,mask){
 A<-crossprod(X,X*w);Ai<-solve(A);b<-drop(solve(A,crossprod(X,y*w)))
 scores<-matrix(0,nrow(f),ncol(X));scores[mask,]<-X*as.numeric(w*(y-X%*%b))
 meat<-matrix(0,ncol(X),ncol(X))
 for(h in unique(full_strata)){
  j<-which(full_strata==h);U<-rowsum(scores[j,,drop=FALSE],full_psu[j],reorder=FALSE)
  nh<-nrow(U);stopifnot(nh>=2);centered<-sweep(U,2,colMeans(U),'-')
  meat<-meat+nh/(nh-1)*crossprod(centered)
 }
 V<-Ai%*%meat%*%Ai;names(b)<-colnames(X);dimnames(V)<-list(colnames(X),colnames(X));list(b=b,V=V)
}
for(nm in names(ys))for(sc in scenarios)for(id in names(sets)){
 key<-paste(nm,sc,id);m<-models[[key]];stopifnot(!is.null(m))
 mask<-if(sc=='all4_common')common else masks[[nm]];z<-f[mask,,drop=FALSE]
 ex<-sets[[id]];if(sc=='wear_normalized')ex[ex=='D']<-'Dn'
 extra<-character();if(sc=='opportunity')extra<-c('mean_wake','valid_days')
 if(sc=='flex_DP'){nl<-intersect(ex,c('D','P'));if(length(nl))extra<-c(extra,paste0(nl,'curve'))}
 form<-as.formula(paste('~',paste(c(Cind,ex,extra),collapse='+')))
 X<-model.matrix(form,z);Xprod<-model.matrix(m)
 stopifnot(setequal(colnames(X),colnames(Xprod)));Xprod<-Xprod[,colnames(X),drop=FALSE]
 maxima['matrix']<-max(maxima['matrix'],near(X,Xprod,paste(key,'matrix')))
 stopifnot(identical(paste(z$cycle,z$SEQN),paste(m$survey.design$variables$cycle,m$survey.design$variables$SEQN)))
 rank<-qr(X)$rank;ddf<-length(unique(full_psu[mask]))-length(unique(full_strata[mask]));rdf<-ddf+1-rank
 stopifnot(rank==ncol(X),rdf==m$df.residual,rdf>0)
 a<-normal_and_variance(X,z[[ys[nm]]],z$WTMEC4YR,mask);B<-a$b;V<-a$V;se<-sqrt(diag(V))
 maxima['coefficient']<-max(maxima['coefficient'],near(B,coef(m)[names(B)],paste(key,'coef')))
 maxima['covariance']<-max(maxima['covariance'],near(V,vcov(m)[names(B),names(B)],paste(key,'vcov')))
 maxima['se']<-max(maxima['se'],near(se,sqrt(diag(vcov(m)))[names(B)],paste(key,'SE')))
 rr<-cr[cr$outcome==nm&cr$scenario==sc&cr$model==id,];stopifnot(nrow(rr)==length(B))
 for(i in seq_len(nrow(rr))){r<-rr[i,];bb<-B[r$term];ss<-se[r$term];ci<-bb+c(-1,1)*qt(.975,rdf)*ss;p<-2*pt(-abs(bb/ss),rdf)
  maxima['ci']<-max(maxima['ci'],near(c(bb,ss,ci),c(r$estimate,r$se,r$lower_95,r$upper_95),paste(key,r$term)))
  maxima['p']<-max(maxima['p'],near(p,r$p_raw,paste(key,r$term,'P')));stopifnot(r$n==nrow(z),r$df==rdf)
 }
 res<-z[[ys[nm]]]-drop(X%*%B);w<-z$WTMEC4YR
 r2<-1-sum(w*res^2)/sum(w*(z[[ys[nm]]]-sum(w*z[[ys[nm]]])/sum(w))^2)
 rmse<-sqrt(sum(w*res^2)/sum(w));fr<-ft[ft$outcome==nm&ft$scenario==sc&ft$model==id,]
 stopifnot(nrow(fr)==1,fr$n==sum(mask),fr$rank==rank,fr$residual_df==rdf)
 maxima['fit']<-max(maxima['fit'],near(c(r2,rmse),c(fr$r2,fr$rmse),paste(key,'fit')))
 if(id=='DPS')for(term in if(sc=='wear_normalized')c('Dn','P','S')else c('D','P','S')){
  block<-term;if(sc=='flex_DP'&&term%in%c('D','P'))block<-c(term,paste0(term,'curve'))
  Fstat<-drop(t(B[block])%*%solve(V[block,block,drop=FALSE],B[block]))/length(block)
  p<-pf(Fstat,length(block),rdf,lower.tail=FALSE)
  computed_tests[[paste(nm,sc,term)]]<-data.frame(outcome=nm,scenario=sc,term=term,p=p,block=paste(block,collapse='+'),df_num=length(block),df_den=rdf)
 }
 comparisons[[key]]<-data.frame(outcome=nm,scenario=sc,model=id,n=sum(mask),rank=rank,design_df=ddf,residual_df=rdf)
}
ct<-do.call(rbind,computed_tests);ct$holm<-rep(NA_real_,nrow(ct))
for(sc in scenarios){j<-which(ct$scenario==sc);stopifnot(length(j)==12);ct$holm[j]<-independent_holm(ct$p[j])}
for(i in seq_len(nrow(tt))){r<-tt[i,];z<-ct[ct$outcome==r$outcome&ct$scenario==r$scenario&ct$term==r$term,];stopifnot(nrow(z)==1)
 maxima['p']<-max(maxima['p'],near(z$p,r$p_raw,paste('increment',r$outcome,r$scenario,r$term)))
 maxima['holm']<-max(maxima['holm'],near(z$holm,r$p_holm12,'Holm12'))
}
write.csv(do.call(rbind,comparisons),'results/independent_model_audit.csv',row.names=FALSE)
write.csv(ct,'results/independent_increment_tests.csv',row.names=FALSE)
ans<-list(completed=TRUE,numeric_agreement=TRUE,models=length(comparisons),primary_models=32,
 max_absolute_differences=as.list(maxima),method='Independently constructed formulas, weighted normal equations, full-frame zero-score stratified PSU sandwich, manual Holm; no producer helper or svyglm used.',
 limitations=c('No reprocessing of raw minutes or DXA source data','Shares base R model.matrix and splines::ns','Numeric agreement is not causal identification or external validation','Numerical tolerance concerns arithmetic equivalence, not a research progression threshold'))
write_json(ans,'results/INDEPENDENT_NUMERIC_REVIEW.json',auto_unbox=TRUE,pretty=TRUE,digits=17)
cat(toJSON(ans,auto_unbox=TRUE,pretty=TRUE,digits=17),'\n')


