sha<-function(p)strsplit(system2('sha256sum',shQuote(p),stdout=TRUE),' ')[[1]][1]
guard<-function(p,h){stopifnot(file.exists(p),identical(sha(p),h));invisible(TRUE)}
rcs<-function(x,k){t<-function(z)pmax(z,0)^3;(t(x-k[1])-t(x-k[2])*(k[3]-k[1])/(k[3]-k[2])+t(x-k[3])*(k[2]-k[1])/(k[3]-k[2]))/(k[3]-k[1])^2}
wquant<-function(x,w,p){stopifnot(all(is.finite(x)),all(is.finite(w)),all(w>0));o<-order(x);x<-x[o];w<-w[o];x[vapply(p,function(z)which(cumsum(w)/sum(w)>=z)[1],integer(1))]}
bh_fixed<-function(p)if(any(!is.finite(p)))rep(NA_real_,length(p))else p.adjust(p,'BH')
interaction_name<-function(nms,term){z<-intersect(c(paste0(term,':cycle_fH'),paste0('cycle_fH:',term)),nms);stopifnot(length(z)==1);z}
base_indicator<-function(v)gsub('(^cycle_fH:|:cycle_fH$)','',v)
term_stats<-function(b,se,df,scale=1){stopifnot(is.finite(b),is.finite(se),se>0,df>0,scale>0);data.frame(estimate=unname(b*scale),se=unname(se*scale),lower=unname((b-qt(.975,df)*se)*scale),upper=unname((b+qt(.975,df)*se)*scale),p=unname(2*pt(-abs(b/se),df)))}
wald_block<-function(fit,terms){b<-coef(fit)[terms];v<-vcov(fit)[terms,terms,drop=FALSE];k<-length(b);F<-as.numeric(crossprod(b,solve(v,b)))/k;data.frame(F=F,df_num=k,df_den=fit$df.residual,p=pf(F,k,fit$df.residual,lower.tail=FALSE))}
condition_index<-function(x,w=NULL){
 if(is.null(colnames(x))){if(all(x[,1]==1))x<-x[,-1,drop=FALSE]}else x<-x[,colnames(x)!='(Intercept)',drop=FALSE]
 if(is.null(w))w<-rep(1,nrow(x));w<-w/sum(w)
 mu<-colSums(x*w);x<-sweep(x,2,mu);ss<-sqrt(colSums(x*x*w))
 if(any(ss<=1e-12))return(Inf)
 z<-sweep(x,2,ss,'/')*sqrt(w);s<-svd(z,nu=0,nv=0)$d
 if(min(s)<=max(s)*1e-12)Inf else max(s)/min(s)
}
make_formula<-function(y,shape,mod,opportunity=TRUE){
 base<-c('quantity_z','intensity_gradient_z','M60_z')
 if(shape=='flex')base<-c(base,paste0(base,'_curve'))
 adjust<-c('ns(age_years_exam,knots=c(14.25,16.9166667),Boundary.knots=c(12,19.9166667))','sex_f','race_f','INDFMPIR','season_f','cycle_f')
 if(opportunity)adjust<-c(adjust,'valid_days','mean_wake')
 extra<-switch(mod,B=character(),A='TAIL_SHARE30_raw',R='DAY_SD_M60_raw',J=c('TAIL_SHARE30_raw','DAY_SD_M60_raw'),A_cycle=c('TAIL_SHARE30_raw','TAIL_SHARE30_raw:cycle_f'),R_cycle=c('DAY_SD_M60_raw','DAY_SD_M60_raw:cycle_f'))
 reformulate(c(base,adjust,extra),response=y)
}
