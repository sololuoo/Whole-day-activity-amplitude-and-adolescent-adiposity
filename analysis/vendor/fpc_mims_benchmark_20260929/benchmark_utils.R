suppressPackageStartupMessages({library(data.table);library(survey);library(splines)})
fpc_terms <- paste0('fpc_svy_z',1:4)
weighted_standardize <- function(x,w) {
 stopifnot(all(is.finite(x)),all(is.finite(w)),all(w>0)); mu<-weighted.mean(x,w)
 sd<-sqrt(weighted.mean((x-mu)^2,w));if(sd<=0)stop('Zero exposure SD')
 list(mean=mu,sd=sd,z=(x-mu)/sd)
}
weighted_correlation <- function(X,w) {
 X<-as.matrix(X);Z<-sweep(X,2,colSums(X*w)/sum(w),'-');V<-crossprod(Z*w,Z)/sum(w)
 cov2cor(V)
}
assert_same_keys <- function(a,b) {
 stopifnot(identical(paste(a$cycle,a$SEQN),paste(b$cycle,b$SEQN)))
 invisible(TRUE)
}
benchmark_formula <- function(y,C,model,volume='daily_mims_z') {
 x<-switch(model,M0=character(),M1=volume,M2=c(volume,'peak60_mims_z'),M3=fpc_terms,M4=c(volume,'peak60_mims_z',fpc_terms))
 if(is.null(x))stop('Unknown model')
 as.formula(paste(y,'~',paste(c(x,C),collapse=' + ')))
}
wald_block <- function(model,terms,condition_limit=1e10,design_stable=TRUE) {
 b<-coef(model)[terms];V<-vcov(model)[terms,terms,drop=FALSE];q<-length(terms);df<-model$df.residual
 if(anyNA(b)||df<=0||qr(V)$rank!=q||any(!is.finite(V)))stop('Unestimable Wald block')
 cond<-kappa(V,exact=TRUE)
 if(!design_stable||!is.finite(cond)||cond>condition_limit) return(data.frame(statistic=NA_real_,numerator_df=q,denominator_df=df,p_raw=NA_real_,covariance_condition=cond,status='WITHHELD_NUMERIC_INSTABILITY'))
 Fv<-as.numeric(crossprod(b,solve(V,b)))/q
 data.table(statistic=Fv,numerator_df=q,denominator_df=df,p_raw=pf(Fv,q,df,lower.tail=FALSE),covariance_condition=cond,status='ESTIMABLE')
}
model_sample_guard <- function(model,des,outcome=NULL) {
 mf<-model.frame(model);v<-des$variables
 rows<-identical(rownames(mf),rownames(v))&&nrow(mf)==nrow(v)
 keyok<-if(is.null(model$survey.design))rows else identical(paste(model$survey.design$variables$cycle,model$survey.design$variables$SEQN),paste(v$cycle,v$SEQN))
 if(!rows||!keyok)stop('Model silently changed the locked domain rows')
 ysame<-if(is.null(outcome))TRUE else identical(as.numeric(model.response(mf)),as.numeric(v[[outcome]]))
 if(!ysame)stop('Model changed locked outcome values')
 data.table(key_identical=keyok,model_rows_identical=rows,outcome_values_identical=ysame,n_actual=nrow(mf))
}
coefficient_table <- function(model) {
 b<-coef(model);se<-sqrt(diag(vcov(model)));df<-model$df.residual
 data.table(term=names(b),estimate=as.numeric(b),se=se,lower_95=b+qt(.025,df)*se,upper_95=b+qt(.975,df)*se,p_raw=2*pt(abs(b/se),df,lower.tail=FALSE),residual_df=df)
}
diagnose_model <- function(model,des) {
 X<-model.matrix(model);w<-as.numeric(weights(des,type='sampling'));Z<-X[,colnames(X)!='(Intercept)',drop=FALSE]
 wz<-sweep(Z,2,colSums(Z*w)/sum(w),'-');sd<-sqrt(colSums(wz^2*w)/sum(w));use<-sd>1e-10
 cond<-kappa(sqrt(w/sum(w))*sweep(wz[,use,drop=FALSE],2,sd[use],'/'),exact=TRUE)
 ex<-intersect(c('daily_mims_z','daily_std1440_z','peak60_mims_z',fpc_terms),colnames(X))
 vif<-rbindlist(lapply(ex,function(v){yy<-X[,v];ZZ<-X[,setdiff(colnames(X),v),drop=FALSE];fit<-lm.wfit(ZZ,yy,w);r2<-1-sum(w*fit$residuals^2)/sum(w*(yy-weighted.mean(yy,w))^2);data.table(term=v,vif=1/(1-r2))}))
 if(!length(ex))vif<-data.table(term=character(),vif=numeric())
 res<-residuals(model,type='response');pred<-fitted(model);yy<-model.response(model.frame(model))
 sst<-sum(w*(yy-weighted.mean(yy,w))^2);sse<-sum(w*res^2)
 hat<-hatvalues(model);db<-dfbeta(model)
 list(summary=data.table(n=nrow(des$variables),design_df=degf(des),residual_df=model$df.residual,rank=qr(X)$rank,columns=ncol(X),condition=cond,kish_n=sum(w)^2/sum(w^2),max_weight_share=max(w)/sum(w),weighted_r2_in_sample=1-sse/sst,weighted_rmse_in_sample=sqrt(sse/sum(w)),weighted_mae_in_sample=sum(w*abs(res))/sum(w),max_hat=max(hat),max_abs_dfbeta=max(abs(db)),residual_abs_fitted_spearman=cor(abs(res),pred,method='spearman')),vif=vif,influence=data.table(cycle=des$variables$cycle,SEQN=des$variables$SEQN,observed=yy,fitted=pred,residual=res,weight=w,hat=hat,max_abs_dfbeta=apply(abs(db),1,max)))
}
pool_models <- function(models,block,condition_limit=1e10) {
 # Sensitivity-only small-design Rubin pooling. Joint approximation mirrors frozen Stage 7.
 Q<-do.call(rbind,lapply(models,coef));U<-lapply(models,vcov);M<-nrow(Q);qb<-colMeans(Q);ub<-Reduce('+',U)/M;B<-cov(Q);T<-ub+(1+1/M)*B;v0<-min(vapply(models,function(x)x$df.residual,numeric(1)))
 r<-(1+1/M)*diag(B)/diag(ub);vo<-ifelse(r>0,(M-1)*(1+1/r)^2,Inf);lam<-ifelse(is.finite(vo),(r+2/(vo+3))/(r+1),0);vobs<-((v0+1)/(v0+3))*v0*(1-lam);df<-ifelse(is.finite(vo),vo*vobs/(vo+vobs),v0)
 se<-sqrt(diag(T));co<-data.table(term=names(qb),estimate=qb,se=se,lower_95=qb+qt(.025,df)*se,upper_95=qb+qt(.975,df)*se,p_raw=2*pt(abs(qb/se),df,lower.tail=FALSE),mi_df=df,missing_information=lam)
 ix<-match(block,names(qb));q<-length(ix)
 vc<-max(kappa(ub[ix,ix,drop=FALSE],exact=TRUE),kappa(T[ix,ix,drop=FALSE],exact=TRUE))
 if(!is.finite(vc)||vc>condition_limit) return(list(coef=co,joint=data.table(statistic=NA_real_,numerator_df=q,denominator_df=v0,p_raw=NA_real_,status='WITHHELD_NUMERIC_INSTABILITY',covariance_condition=vc)))
 rj<-(1+1/M)*sum(diag(solve(ub[ix,ix,drop=FALSE],B[ix,ix,drop=FALSE])))/q;voj<-if(rj>0)(M-1)*(1+1/rj)^2 else Inf;lj<-if(is.finite(voj))(rj+2/(voj+3))/(rj+1)else 0;vob<-((v0+1)/(v0+3))*v0*(1-lj);dfj<-if(is.finite(voj))voj*vob/(voj+vob)else v0
 Fv<-as.numeric(crossprod(qb[ix],solve(T[ix,ix,drop=FALSE],qb[ix])))/q
 list(coef=co,joint=data.table(statistic=Fv,numerator_df=q,denominator_df=dfj,p_raw=pf(Fv,q,dfj,lower.tail=FALSE),status='ESTIMABLE',covariance_condition=vc,method='Approximate pooled Wald; mirrors frozen Stage7; sensitivity only'))
}
