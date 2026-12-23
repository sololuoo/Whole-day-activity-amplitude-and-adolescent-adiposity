# Independent synthetic QR and joint-replicate covariance tests. No study data.
suppressPackageStartupMessages(library(quantreg))
suppressPackageStartupMessages(library(survey))
set.seed(202610071)
n <- 601L
X <- cbind(`(Intercept)`=1, x=rnorm(n), z=runif(n,-1,1))
y <- 2 + X[,2]*.7 - X[,3]*.3 + rt(n,7)
w <- runif(n,.3,2)
taus <- c(.25,.5,.75)
loss <- function(b, ww, tau) {r<-y-drop(X%*%b); sum(ww*r*(tau-(r<0)))}
fit <- function(ww,tau,method='fn') {
  keep<-is.finite(ww)&ww>0
  stopifnot(length(ww)==n,all(ww>=0),qr(X[keep,,drop=FALSE])$rank==ncol(X))
  quantreg::rq.wfit(X[keep,,drop=FALSE],y[keep],weights=ww[keep]/mean(ww[keep]),tau=tau,method=method)$coefficients
}
for(tau in taus) {
  b0<-quantreg::rq.fit(X,y,tau=tau,method='fn')$coefficients
  b1<-fit(rep(1,n),tau)
  stopifnot(max(abs(b0-b1))<1e-8)
  b<-fit(w,tau); bc<-fit(w*137,tau)
  stopifnot(max(abs(b-bc))<1e-7)
  bb<-fit(w,tau,'br')
  stopifnot(abs(loss(b,w,tau)-loss(bb,w,tau))/max(1,loss(bb,w,tau))<1e-7)
  wz<-w;wz[seq_len(40)]<-0
  bz<-fit(wz,tau)
  bz2<-quantreg::rq.wfit(X[-seq_len(40),],y[-seq_len(40)],weights=wz[-seq_len(40)]/mean(wz[-seq_len(40)]),tau=tau,method='fn')$coefficients
  stopifnot(max(abs(bz-bz2))<1e-8)
}
# Vector rq sorts tau; low-level rq.wfit does not support vector tau.
dat<-data.frame(y=y,x=X[,2],z=X[,3])
qvec<-quantreg::rq(y~x+z,data=dat,weights=w,tau=rev(taus),method='fn')
stopifnot(identical(qvec$tau,taus))
for(j in seq_along(taus))stopifnot(max(abs(qvec$coefficients[,j]-fit(w,taus[j])))<1e-6)
# Weighted intercept-only QR must recover ordered conditional location estimates.
qint<-sapply(taus,function(t)quantreg::rq.wfit(matrix(1,n,1),y,weights=w,tau=t,method='br')$coefficients)
stopifnot(all(diff(qint)>0))
# Common replicates provide cross-tau covariance; separate diagonal SEs are insufficient.
B<-999L;theta<-rnorm(6);rep<-matrix(rnorm(B*6),B,6)+matrix(theta,B,6,byrow=TRUE)
rs<-runif(B,.4,1.4);scale<-.002
D<-sweep(rep,2,theta,'-')
V<-scale*crossprod(D,D*rs)
Vmanual<-Reduce('+',lapply(seq_len(B),function(i)scale*rs[i]*tcrossprod(D[i,])))
stopifnot(max(abs(V-Vmanual))<1e-12,max(abs(V-t(V)))<1e-12,min(eigen(V,symmetric=TRUE)$values)>0)
Vsurvey<-survey::svrVar(rep,scale=scale,rscales=rs,mse=TRUE,coef=theta)
stopifnot(max(abs(V-Vsurvey))<1e-12)
L<-matrix(0,2,6);L[1,c(1,3)]<-c(-1,1);L[2,c(2,6)]<-c(-1,1)
VL<-L%*%V%*%t(L)
VL2<-scale*crossprod(D%*%t(L),(D%*%t(L))*rs)
stopifnot(max(abs(VL-VL2))<1e-12)
Fwald<-drop(t(L%*%theta)%*%solve(VL,L%*%theta))/nrow(L)
stopifnot(is.finite(Fwald),Fwald>=0)
# Singularity is a gate, never fixed by silently changing the covariate model.
Xs<-cbind(X,duplicate_x=X[,2]);stopifnot(qr(Xs)$rank<ncol(Xs))
cat('PASS: equal weights, common-scale invariance, fn/br objective, zero-weight removal, tau mapping, ordered intercept QR, covariance and joint contrast, rank gate\n')
# Exercise implementation as well as the independent mathematical references.
if(file.exists('qr_functions.R')) {
  source('qr_functions.R')
  implementation<-fit_qr(X,y,w,compare=TRUE)
  stopifnot(implementation$ok)
  independent<-sapply(taus,function(t)fit(w,t))
  stopifnot(max(abs(implementation$coef-as.vector(independent)))<1e-7)
  wz<-w;wz[1:40]<-0;zero_impl<-fit_qr(X,y,wz)
  stopifnot(zero_impl$ok,zero_impl$n_positive==n-40)
  zero_ref<-sapply(taus,function(t)fit(wz,t))
  stopifnot(max(abs(zero_impl$coef-as.vector(zero_ref)))<1e-7)
  singular_impl<-fit_qr(Xs,y,w)
  stopifnot(!singular_impl$ok)
  stopifnot(max(abs(joint_cov(rep,theta,scale,rs)-Vsurvey))<1e-12)
  dummy<-rep(0,6);names(dummy)<-as.vector(outer(c('daily_mims_z','peak60_mims_z'),as.character(taus),paste,sep='@'))
  LL<-contrast_matrix(dummy)
  stopifnot(identical(unname(which(LL[1,]!=0)),c(1L,5L)),identical(unname(which(LL[2,]!=0)),c(2L,6L)),all(LL[,1:2]==-diag(2)),all(LL[,5:6]==diag(2)))
  cat('PASS: study implementation agrees with independent synthetic references\n')
}
