suppressPackageStartupMessages({library(survey);library(splines);library(jsonlite)})
o<-readRDS('private_derived/frame.rds');f<-o$f;m<-readRDS('private_derived/models.rds')[["total_fat primary C"]]
idx<-which(o$masks$total_fat);X<-model.matrix(m);y<-f$DXDTOPF[idx];w<-f$WTMEC4YR[idx]
A<-crossprod(X,X*w);Ai<-solve(A);b<-drop(solve(A,crossprod(X,y*w)));r<-as.numeric(y-X%*%b)
scores<-matrix(0,nrow(f),ncol(X));scores[idx,]<-X*as.numeric(w*r)
psu<-paste(f$SDMVSTRA,f$SDMVPSU,sep=':');h<-as.character(f$SDMVSTRA);meat<-matrix(0,ncol(X),ncol(X))
for(hh in unique(h)){j<-which(h==hh);uu<-rowsum(scores[j,,drop=FALSE],psu[j],reorder=FALSE);nn<-nrow(uu);cc<-sweep(uu,2,colMeans(uu),'-');meat<-meat+nn/(nn-1)*crossprod(cc)}
v<-Ai%*%meat%*%Ai;vp<-vcov(m)
print(data.frame(term=colnames(X),coef=b,prod_coef=coef(m),var=diag(v),prodvar=diag(vp),ratio=diag(v)/diag(vp)))
print(c(maxcoef=max(abs(b-coef(m))),maxvcov=max(abs(v-vp)),weightdiff=max(abs(w-as.numeric(weights(m$survey.design)))),rresponse=max(abs(r-as.numeric(residuals(m,type='response'))))))
print(summary(m$survey.design)); print(m$survey.design$fpc);print(m$survey.design$has.strata)
print(getS3method('svyglm','survey.design'))
print(survey:::svy.varcoef)
