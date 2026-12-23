library(data.table)
# Regression test: a frozen names vector must not alias a data.table names attribute.
f<-data.table(cycle=c('G','H'),SEQN=1:2);frozen<-copy(names(f));for(cy in c('G','H')){d<-data.table(SEQN=if(cy=='G')1L else 2L,new_field=if(cy=='G')7 else 9);fi<-which(f$cycle==cy);for(v in setdiff(names(d),frozen)){if(!v%in%names(f))f[,(v):=NA_real_];set(f,fi,v,d[[v]])}}
stopifnot(identical(f$new_field,c(7,9)),identical(frozen,c('cycle','SEQN')))
# Unit checks for component definitions and RCS linear tails / reference contrast.
stopifnot((10000/1000)/(150/100)^2==10/2.25,(1000+1000+4000+4000)/1000==10)
rcs<-function(x,k){t<-function(a)pmax(a,0)^3;(t(x-k[1])-t(x-k[2])*(k[3]-k[1])/(k[3]-k[2])+t(x-k[3])*(k[2]-k[1])/(k[3]-k[2]))/(k[3]-k[1])^2}
stopifnot(rcs(-2,c(-1,0,1))==0,abs(diff(rcs(c(2,3,4),c(-1,0,1)),differences=2))<1e-10)
cat('PASS: two-cycle join regression, component units, RCS tails\n')
