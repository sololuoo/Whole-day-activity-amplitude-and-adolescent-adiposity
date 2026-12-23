# Independent synthetic test of shared joint covariance and MI scalar contrasts.
set.seed(202610074);m<-40L;p<-6L;dfcom<-11
Q<-matrix(rnorm(m*p,.1,.06),m,p)
UU<-lapply(1:m,function(i){A<-matrix(rnorm(p*p),p,p);crossprod(A)*.004+diag(.02,p)})
U<-Reduce('+',UU)/m;B<-cov(Q);T<-U+(1+1/m)*B;theta<-colMeans(Q)
L<-matrix(0,2,p);L[1,c(1,5)]<-c(-1,1);L[2,c(2,6)]<-c(-1,1)
for(ll in list(diag(p),L)) {
 for(j in 1:nrow(ll)) {
  l<-ll[j,];est<-sum(l*theta);up<-drop(l%*%U%*%l);bp<-drop(l%*%B%*%l)
  total<-up+(1+1/m)*bp
  qdirect<-drop(Q%*%l);udirect<-vapply(UU,function(V)drop(l%*%V%*%l),numeric(1))
  stopifnot(abs(est-mean(qdirect))<1e-12,abs(up-mean(udirect))<1e-12,abs(bp-var(qdirect))<1e-12,abs(total-drop(l%*%T%*%l))<1e-12)
  lambda<-(1+1/m)*bp/total
  old<-(m-1)/lambda^2;observed<-(dfcom+1)/(dfcom+3)*dfcom*(1-lambda)
  df<-1/(1/old+1/observed)
  stopifnot(is.finite(df),df>0,df<dfcom)
  if(requireNamespace('mice',quietly=TRUE)) {
    ref<-mice::pool.scalar(qdirect,udirect,n=dfcom+1,k=1)
    stopifnot(abs(ref$qbar-est)<1e-12,abs(ref$t-total)<1e-12,abs(ref$df-df)<1e-10)
  }
 }
}
cat('PASS: full Rubin covariance, scalar slopes and paired contrasts, direct scalar references and approximate Barnard-Rubin df\n')
# Rao-Wu subbootstrap uses 1/(B-1), unlike a generic 1/B convention.
full_B<-999L;sub_B<-399L;full_scale<-1/(full_B-1)
wrong_scale<-full_scale*full_B/sub_B
correct_scale<-full_scale*(full_B-1)/(sub_B-1)
factor<-correct_scale/wrong_scale
DD<-matrix(rnorm(sub_B*p),sub_B,p)
wrong_cov<-wrong_scale*crossprod(DD)
direct_cov<-crossprod(DD)/(sub_B-1)
stopifnot(abs(correct_scale-1/398)<1e-15,max(abs(wrong_cov*factor-direct_cov))<1e-12)
stopifnot(abs(factor-1.001509046735177)<1e-14)
cat('PASS: subbootstrap subset (B-1)/(R-1) scaling, cached covariance correction agrees with direct reconstruction\n')
