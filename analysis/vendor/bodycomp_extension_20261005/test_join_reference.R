# Synthetic regression test: data.table names aliasing and cycle-complete joins.
suppressPackageStartupMessages(library(data.table))
aliased<-data.table(original=1)
unsafe_names<-names(aliased)
aliased[,new_field:=2]
stopifnot('new_field'%in%unsafe_names)

f<-data.table(cycle=c('G','H'),SEQN=c(101,101),DXDTOPF=c(20,30))
frozen_fields<-data.table::copy(names(f))
original_names<-data.table::copy(names(f))
sources<-list(G=data.table(SEQN=101,DXDTOPF=999,DXDTOFAT=11000,DXXVFATM=111),H=data.table(SEQN=101,DXDTOPF=999,DXDTOFAT=22000,DXXVFATM=222))
audit<-list()
for(cy in c('G','H')){
 d<-sources[[cy]];fi<-which(f$cycle==cy);di<-match(f$SEQN[fi],d$SEQN)
 for(v in setdiff(names(d),frozen_fields)){
  if(!v%in%names(f))f[,(v):=NA_real_]
  values<-as.numeric(d[[v]][di]);set(f,fi,v,values)
  audit[[paste(cy,v)]]<-data.table(cycle=cy,field=v,nonmissing=sum(!is.na(values)))
 }
}
a<-rbindlist(audit)
stopifnot(identical(frozen_fields,original_names),identical(f$DXDTOPF,c(20,30)),identical(f$DXDTOFAT,c(11000,22000)),identical(f$DXXVFATM,c(111,222)))
for(v in c('DXDTOFAT','DXXVFATM')){
 z<-a[field==v];stopifnot(nrow(z)==2L,setequal(z$cycle,c('G','H')),all(z$nonmissing==1L))
}
cat('JOIN_REFERENCE_AND_BOTH_CYCLES_REGRESSION_PASS\n')
