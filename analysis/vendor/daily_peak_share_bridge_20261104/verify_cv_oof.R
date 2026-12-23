# Independent OOF arithmetic plus direct normal-equation prediction checks.
suppressPackageStartupMessages({library(splines);library(jsonlite)})
obj<-readRDS('private_derived/frame.rds');fm<-readRDS('private_derived/cv_folds.rds')
tab<-read.csv('results/cv/repeat_metrics.csv');f<-obj$f
maximum_metric<-0;maximum_prediction<-0;metric_comparisons<-0;refits<-0
for(nm in names(obj$ys)){
 mask<-obj$masks[[nm]];d<-f[mask,,drop=FALSE];z<-readRDS(paste0('private_derived/cv_oof_',nm,'.rds'))
 stopifnot(identical(paste(d$cycle,d$SEQN),paste(z$cycle,z$SEQN)),identical(as.numeric(d[[obj$ys[nm]]]),z$observed),identical(as.numeric(d$WTMEC4YR),z$weight))
 y<-z$observed;w<-z$weight;denom<-sum(w*(y-sum(w*y)/sum(w))^2)
 for(r in 1:50)for(id in names(obj$sets)){
  pr<-z$predictions[,id,r];stopifnot(all(is.finite(pr)))
  e<-y-pr;values<-c(sqrt(sum(w*e^2)/sum(w)),sum(w*abs(e))/sum(w),1-sum(w*e^2)/denom)
  q<-tab[tab$outcome==nm&tab$repeat_id==r&tab$model==id,];stopifnot(nrow(q)==1)
  maximum_metric<-max(maximum_metric,abs(values-unlist(q[,c('RMSE','MAE','R2')],use.names=FALSE)))
  metric_comparisons<-metric_comparisons+1L
 }
 # All models and folds of the first fixed repetition: 160 direct refits total.
 psu<-paste(d$cycle,d$SDMVSTRA,d$SDMVPSU,sep=':');fold<-fm$assignments[match(psu,fm$groups$psu_key),1]
 stopifnot(!anyNA(fold))
 for(id in names(obj$sets)){
  X<-model.matrix(as.formula(paste('~',paste(c(obj$C,obj$sets[[id]]),collapse='+'))),d)
  for(k in 1:5){tr<-fold!=k;te<-fold==k;stopifnot(!length(intersect(unique(psu[tr]),unique(psu[te]))))
   wn<-w[tr]/sum(w[tr]);XX<-X[tr,,drop=FALSE]
   beta<-solve(crossprod(XX,XX*wn),crossprod(XX,y[tr]*wn))
   pred<-as.vector(X[te,,drop=FALSE]%*%beta)
   maximum_prediction<-max(maximum_prediction,abs(pred-z$predictions[te,id,1]))
   refits<-refits+1L
  }
 }
}
stopifnot(maximum_metric<1e-10,maximum_prediction<1e-7,metric_comparisons==1600,refits==160)
write_json(list(arithmetic_agrees=TRUE,metric_comparisons=metric_comparisons,independent_normal_equation_refits=refits,
 max_metric_difference=maximum_metric,max_first_repeat_prediction_difference=maximum_prediction,
 scope='All stored OOF prediction metrics independently recalculated; all 32 models and five folds in first repetition refitted by direct normal equations; not an external validation'),
 'results/cv/independent_oof_check.json',auto_unbox=TRUE,pretty=TRUE)
cat('CV OOF independent checks:',metric_comparisons,'metric rows;',refits,'normal-equation fits; max differences',maximum_metric,maximum_prediction,'\n')
