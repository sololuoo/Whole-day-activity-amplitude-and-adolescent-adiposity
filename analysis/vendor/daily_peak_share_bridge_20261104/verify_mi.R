# Independent re-evaluation of every MI linear fit and Rubin summaries.
suppressPackageStartupMessages({library(splines);library(mice);library(jsonlite)})
o<-readRDS('private_derived/frame.rds');f<-o$f
stopifnot(nrow(f)==19151,!anyDuplicated(paste(f$cycle,f$SEQN)))
Cind<-'ns(age_years_exam,knots=c(14.25,16.9166667),Boundary.knots=c(12,19.9166667))*sex_f + race_f + INDFMPIR + household_education_f + season_f + cycle_f'
sets<-list(DP=c('D','P'),DS=c('D','S'),PS=c('P','S'),DPS=c('D','P','S'))
stratum<-as.character(f$SDMVSTRA);psu<-paste(f$SDMVSTRA,f$SDMVPSU,sep=':')
allgroups<-unique(data.frame(stratum=stratum,psu=psu));stopifnot(!anyDuplicated(allgroups$psu))
maxima<-c(coefficient=0,within_covariance=0,between_covariance=0,total_covariance=0,pooled_coef=0,ci=0,p=0,df=0,holm=0)
mx<-function(x)if(length(x))max(abs(x))else 0
near<-function(x,y,where){stopifnot(length(x)==length(y),all(is.finite(x)),all(is.finite(y)));e<-mx(x-y);if(e>2e-6*(1+mx(y)))stop(paste('MI_NUMERIC_MISMATCH',where,e));e}
solve_and_sandwich<-function(X,y,w,idx){
 A<-crossprod(X,X*w);Ai<-solve(A);bb<-drop(solve(A,crossprod(X,y*w)));names(bb)<-colnames(X)
 s<-X*as.numeric(w*(y-X%*%bb));u<-rowsum(s,psu[idx],reorder=FALSE)
 U<-matrix(0,nrow(allgroups),ncol(X));U[match(rownames(u),allgroups$psu),]<-u
 M<-matrix(0,ncol(X),ncol(X))
 for(h in unique(allgroups$stratum)){g<-U[allgroups$stratum==h,,drop=FALSE];nh<-nrow(g);stopifnot(nh>=2);g<-sweep(g,2,colMeans(g),'-');M<-M+nh/(nh-1)*crossprod(g)}
 V<-Ai%*%M%*%Ai;dimnames(V)<-list(colnames(X),colnames(X));list(b=bb,V=V)
}
out<-list();audits<-list();nfit<-0
for(nm in names(o$ys)){
 y<-o$ys[nm];mask<-o$valid[[nm]]&o$ref;idx<-which(mask);d<-f[idx,,drop=FALSE]
 imp<-readRDS(paste0('private_derived/MI_',nm,'.rds'))
 pp<-readRDS(paste0('private_derived/MI_pool_',nm,'.rds'))
 stopifnot(imp$m==40,nrow(imp$data)==nrow(d))
 Q<-setNames(lapply(sets,function(z)list()),names(sets));V<-Q;dfs<-Q
 for(i in 1:40){zi<-complete(imp,i);dd<-d;dd$INDFMPIR<-zi$INDFMPIR;dd$household_education_f<-factor(zi$household_education_f,levels=levels(f$household_education_f))
  for(v in c('D','P','S',y))stopifnot(identical(as.numeric(zi[[v]]),as.numeric(d[[v]])))
  stopifnot(all(is.finite(dd$INDFMPIR)),all(dd$INDFMPIR>=0&dd$INDFMPIR<=5),!anyNA(dd$household_education_f))
  for(id in names(sets)){
   X<-model.matrix(as.formula(paste('~',paste(c(Cind,sets[[id]]),collapse='+'))),dd)
   stopifnot(nrow(X)==nrow(dd),qr(X)$rank==ncol(X))
   ddf<-length(unique(psu[idx]))-length(unique(stratum[idx]));df<-ddf+1-ncol(X);stopifnot(df>0)
   z<-solve_and_sandwich(X,dd[[y]],dd$WTMEC4YR,idx);stopifnot(setequal(names(z$b),colnames(pp[[id]]$Q)))
   nms<-colnames(pp[[id]]$Q);bb<-z$b[nms];VV<-z$V[nms,nms,drop=FALSE]
   maxima['coefficient']<-max(maxima['coefficient'],near(bb,pp[[id]]$Q[i,],paste(nm,id,i)))
   Q[[id]][[i]]<-bb;V[[id]][[i]]<-VV;dfs[[id]][[i]]<-df;nfit<-nfit+1
  }
 }
 for(id in names(sets)){
  qq<-do.call(rbind,Q[[id]]);M<-nrow(qq);qb<-colMeans(qq)
  Ub<-Reduce('+',V[[id]])/M;B<-crossprod(sweep(qq,2,qb,'-'))/(M-1);T<-Ub+(1+1/M)*B
  maxima['within_covariance']<-max(maxima['within_covariance'],near(Ub,pp[[id]]$U,paste(nm,id,'U')))
  maxima['between_covariance']<-max(maxima['between_covariance'],near(B,pp[[id]]$B,paste(nm,id,'B')))
  maxima['total_covariance']<-max(maxima['total_covariance'],near(T,pp[[id]]$T,paste(nm,id,'T')))
  relative<-(1+1/M)*diag(B)/diag(Ub)
  lambda<-(1+1/M)*diag(B)/diag(T)
  dfold<-(M-1)/lambda^2
  df0<-min(unlist(dfs[[id]]));dfobs<-df0*(df0+1)/(df0+3)*(1-lambda)
  df<-1/(1/dfold+1/dfobs)
  ss<-sqrt(diag(T));p<-2*pt(-abs(qb/ss),df);lo<-qb-qt(.975,df)*ss;hi<-qb+qt(.975,df)*ss
  tab<-as.data.frame(pp[[id]]$table);j<-match(names(qb),tab$term);stopifnot(!anyNA(j));tab<-tab[j,]
  maxima['pooled_coef']<-max(maxima['pooled_coef'],near(qb,tab$estimate,paste(nm,id,'pooled')))
  maxima['df']<-max(maxima['df'],near(df,tab$df,paste(nm,id,'df')))
  maxima['ci']<-max(maxima['ci'],near(c(ss,lo,hi),c(tab$se,tab$lower_95,tab$upper_95),paste(nm,id,'CI')))
  maxima['p']<-max(maxima['p'],near(p,tab$p_raw,paste(nm,id,'P')))
  out[[paste(nm,id)]]<-data.frame(outcome=nm,model=id,term=names(qb),estimate=qb,se=ss,lower_95=lo,upper_95=hi,p_raw=p,df=df,n=length(idx),m=M)
  audits[[paste(nm,id)]]<-data.frame(outcome=nm,model=id,n=length(idx),m=M,rank=ncol(qq),complete_data_df=df0)
 }
 cat('INDEPENDENT_MI_COMPLETE',nm,'\n')
}
all<-do.call(rbind,out);all$p_holm12<-NA_real_;j<-which(all$model=='DPS'&all$term%in%c('D','P','S'));stopifnot(length(j)==12)
p<-all$p_raw[j];ord<-order(p);adj<-numeric(length(p));adj[ord]<-pmin(1,cummax(p[ord]*(length(p)-seq_along(p)+1)));all$p_holm12[j]<-adj
prod<-read.csv('results/MI_coefficients.csv',check.names=FALSE)
for(i in seq_len(nrow(all))){r<-all[i,];z<-prod[prod$outcome==r$outcome&prod$model==r$model&prod$term==r$term,];stopifnot(nrow(z)==1)
 maxima['pooled_coef']<-max(maxima['pooled_coef'],near(r$estimate,z$estimate,'export coefficient'))
 maxima['p']<-max(maxima['p'],near(r$p_raw,z$p_raw,'export P'))
 if(is.finite(r$p_holm12))maxima['holm']<-max(maxima['holm'],near(r$p_holm12,z$p_holm12,'export Holm12'))
}
write.csv(do.call(rbind,audits),'results/independent_MI_model_audit.csv',row.names=FALSE)
write.csv(all,'results/independent_MI_coefficients.csv',row.names=FALSE)
ans<-list(completed=TRUE,numeric_agreement=TRUE,imputed_datasets=160,models_recomputed=nfit,max_absolute_differences=as.list(maxima),
 method='Independent weighted normal equations and full-frame PSU score covariance for all 640 MI fits, followed by independent Rubin and standard Barnard-Rubin finite-df calculations.',
 limitations=c('Uses saved imputed datasets; does not independently generate imputations','Barnard-Rubin complete-data df uses survey model residual df; validity still relies on imputation assumptions and a finite-df approximation','No causal, external validation or MAR assumption validation'))
write_json(ans,'results/INDEPENDENT_MI_REVIEW.json',auto_unbox=TRUE,pretty=TRUE,digits=17)
cat(toJSON(ans,auto_unbox=TRUE,pretty=TRUE,digits=17),'\n')

