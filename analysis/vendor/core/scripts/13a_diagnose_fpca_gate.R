#!/usr/bin/env Rscript
args<-commandArgs(trailingOnly=TRUE);root<-normalizePath(if(length(args))args[[1]] else ".",mustWork=TRUE)
source(file.path(root,"scripts","stage4_utils.R"));library(data.table)
obj<-readRDS(file.path(root,"data_derived","curve_stage3","pax_person_curve_matrix.rds"));Y<-unname(obj$curve)
mec<-as.data.table(readRDS(file.path(root,"data_derived","mec_full_frame.rds")))
meta<-merge(as.data.table(obj$key),mec[,.(cycle,SEQN,RIDAGEYR,RIDEXAGM)],by=c("cycle","SEQN"),all.x=TRUE,sort=FALSE)
meta[,ord:=match(paste(cycle,SEQN),paste(obj$key$cycle,obj$key$SEQN))];setorder(meta,ord)
out<-list();ii<-0L
for(nb in c(9L,15L,21L,25L,29L,35L,49L)){
 d<-fourier_design(288L,nb,24);BtB<-crossprod(d$B)
 for(lam in c(0,1e-6,1e-4,1e-2,1,1e2,1e4,1e6)){
  A<-solve(BtB+lam*d$R,t(d$B));fit<-(Y%*%t(A))%*%t(d$B);co<-fit%*%d$Q;fp<-fit_fpca(co,d$Q,ncomp=4)
  ii<-ii+1L;out[[ii]]<-data.table(basis=nb,lambda=lam,effective_df=sum(diag(d$B%*%A)),rmse=sqrt(mean((Y-fit)^2)),
   v1=fp$variance[1],v2=fp$variance[2],v3=fp$variance[3],v4=fp$variance[4],cum4=sum(fp$variance[1:4]))
 }
}
tab<-rbindlist(out);fwrite(tab,file.path(root,"results","qc","stage4","fpca_gate_diagnostics.csv"));print(tab)
# Direct 288-point PCA and integer-age sensitivity.
direct<-prcomp(Y,center=TRUE,scale.=FALSE);cat("Direct raw cum4",sum(direct$sdev[1:4]^2)/sum(direct$sdev^2),"\n")
idx<-which(meta$RIDAGEYR>=12&meta$RIDAGEYR<=19);dd<-fourier_design(288L,25L,24);sm<-smooth_fourier_gcv(Y[idx,,drop=FALSE],dd);ff<-fit_fpca(sm$coords,dd$Q,ncomp=4)
cat("Integer-age n",length(idx),"lambda",sm$lambda,"edf",sm$effective_df,"cum4",sum(ff$variance[1:4]),"\n")
