suppressPackageStartupMessages({library(quantreg);library(survey);library(data.table);library(jsonlite);library(splines)})
taus<-c(.25,.50,.75)
loss<-function(X,y,w,b,tau){r<-y-drop(X%*%b);sum(w*r*(tau-(r<0)))}
fit_qr<-function(X,y,w,compare=FALSE){
 stopifnot(length(w)==nrow(X),length(y)==nrow(X),all(is.finite(w)),all(w>=0),all(is.finite(X)),all(is.finite(y)))
 keep<-w>0
 if(sum(keep)<ncol(X))return(list(ok=FALSE,rank=0L,n_positive=sum(keep),warnings='INSUFFICIENT_POSITIVE_WEIGHT_ROWS'))
 xx<-X[keep,,drop=FALSE];yy<-y[keep];ww<-w[keep]/mean(w[keep]);rank<-qr(xx)$rank
 if(rank!=ncol(X))return(list(ok=FALSE,rank=rank,n_positive=sum(keep),warnings='RANK_DEFICIENT_POSITIVE_WEIGHT_ROWS'))
 out<-matrix(NA_real_,ncol(X),length(taus),dimnames=list(colnames(X),as.character(taus)));warnings<-character();fallback<-0L;maxgap<-0;nit<-0L
 for(j in seq_along(taus)){
  warning1<-character();b1<-tryCatch(withCallingHandlers(quantreg::rq.wfit(xx,yy,taus[j],ww,method='fn'),warning=function(e){warning1<<-c(warning1,conditionMessage(e));invokeRestart('muffleWarning')}),error=function(e){warning1<<-c(warning1,conditionMessage(e));NULL})
  warnings<-c(warnings,warning1);valid1<-!is.null(b1)&&length(b1$coefficients)==ncol(X)&&all(is.finite(b1$coefficients))
  if(valid1&&!is.null(b1$nit))nit<-max(nit,b1$nit)
  if(compare||length(warning1)||!valid1){
   warning2<-character();b2<-tryCatch(withCallingHandlers(quantreg::rq.wfit(xx,yy,taus[j],ww,method='br'),warning=function(e){warning2<<-c(warning2,conditionMessage(e));invokeRestart('muffleWarning')}),error=function(e){warning2<<-c(warning2,conditionMessage(e));NULL})
   warnings<-c(warnings,warning2);valid2<-!is.null(b2)&&length(b2$coefficients)==ncol(X)&&all(is.finite(b2$coefficients))
   # A finite vector does not certify optimization. Only a non-unique BR
   # solution with an independent finite FN objective check is allowable.
   if(length(warning2)&&(!valid1||any(!grepl('Solution may be nonunique',warning2,fixed=TRUE))))valid2<-FALSE
   if(!valid2)return(list(ok=FALSE,rank=rank,n_positive=sum(keep),warnings=paste(unique(warnings),collapse=' | ')))
   if(valid1){a<-loss(xx,yy,ww,b1$coefficients,taus[j]);b<-loss(xx,yy,ww,b2$coefficients,taus[j]);gap<-abs(a-b)/max(1,abs(b));maxgap<-max(maxgap,gap);if(gap>1e-7)return(list(ok=FALSE,rank=rank,n_positive=sum(keep),warnings=paste('SOLVER_OBJECTIVE_DISAGREEMENT',gap)))}
   if(!valid1||length(warning1)){b1<-b2;fallback<-fallback+1L}
  }
  out[,j]<-b1$coefficients
 }
 b<-as.vector(out);names(b)<-as.vector(outer(colnames(X),as.character(taus),paste,sep='@'))
 list(ok=TRUE,coef=b,rank=rank,n_positive=sum(keep),warnings=paste(unique(warnings),collapse=' | '),fallback=fallback,max_objective_gap=maxgap,max_solver_nit=nit)
}
joint_cov<-function(reps,theta,scale,rscales){
 D<-sweep(reps,2,theta,'-');V<-crossprod(D*sqrt(rscales))*scale
 verify<-survey::svrVar(reps,scale=scale,rscales=rscales,mse=TRUE,coef=theta)
 stopifnot(max(abs(V-verify))<1e-10,all(is.finite(V)),min(eigen(V,symmetric=TRUE,only.values=TRUE)$values)>-1e-8)
 V
}
exposure_indices<-function(theta,vol='daily_mims_z')which(names(theta)%in%as.vector(outer(c(vol,'peak60_mims_z'),as.character(taus),paste,sep='@')))
summary_qr<-function(theta,V,df,scenario,n,B){
 stopifnot(length(theta)==nrow(V),all(diag(V)>0),df>0)
 z<-data.table(term=sub('@.*','',names(theta)),tau=as.numeric(sub('.*@','',names(theta))),estimate=as.numeric(theta),se=sqrt(diag(V)))
 z[,`:=`(lower_95=estimate+qt(.025,df)*se,upper_95=estimate+qt(.975,df)*se,p_raw=2*pt(-abs(estimate/se),df),df=df,scenario=scenario,n=n,B=B)]
 z[,p_holm6:=p.adjust(p_raw,'holm')];z
}
contrast_matrix<-function(theta){
 terms<-unique(sub('@.*','',names(theta)));L<-matrix(0,length(terms),length(theta),dimnames=list(terms,names(theta)))
 for(term in terms){L[term,paste0(term,'@0.75')]<-1;L[term,paste0(term,'@0.25')]<- -1};L
}
summary_contrasts<-function(theta,V,df,scenario,n,B){
 L<-contrast_matrix(theta);b<-drop(L%*%theta);VV<-L%*%V%*%t(L);z<-data.table(term=rownames(L),contrast='Q75_minus_Q25',estimate=b,se=sqrt(diag(VV)))
 z[,`:=`(lower_95=estimate+qt(.025,df)*se,upper_95=estimate+qt(.975,df)*se,p_raw=2*pt(-abs(estimate/se),df),df=df,scenario=scenario,n=n,B=B)];z[,p_holm2:=p.adjust(p_raw,'holm')];z
}
run_replicates<-function(X,y,W,workers=4L,label=''){
 results<-parallel::mclapply(seq_len(ncol(W)),function(b)fit_qr(X,y,W[,b]),mc.cores=workers,mc.preschedule=TRUE)
 audit<-rbindlist(lapply(seq_along(results),function(b){r<-results[[b]];data.table(replicate=b,ok=isTRUE(r$ok),rank=if(is.null(r$rank))NA_integer_ else r$rank,n_positive=if(is.null(r$n_positive))NA_integer_ else r$n_positive,warnings=if(is.null(r$warnings))'UNKNOWN_WORKER_FAILURE'else r$warnings,fallback=if(is.null(r$fallback))NA_integer_ else r$fallback,scenario=label)}))
 fwrite(audit,paste0('results/replicate_audit_',label,'.csv'))
 if(!all(audit$ok))stop('Replicate failure: all audit rows retained; no inference delivered')
 list(coef=do.call(rbind,lapply(results,'[[','coef')),audit=audit)
}
crossing<-function(X,theta,w){
 b<-matrix(theta,nrow=ncol(X));q<-X%*%b;bad<-q[,1]>q[,2]+1e-7|q[,2]>q[,3]+1e-7
 data.table(n=sum(bad),fraction=mean(bad),weighted_fraction=sum(w[bad])/sum(w),max_violation=max(0,q[,1]-q[,2],q[,2]-q[,3]))
}
