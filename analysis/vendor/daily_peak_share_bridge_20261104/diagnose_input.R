a<-readRDS('@STAGE_ROOT@/bodycomp_extension_20261005/private_derived/stageA.rds')
b<-readRDS('@SHARE30_FRAME@')
f<-a$full$variables;b<-b[match(paste(f$cycle,f$SEQN),paste(b$cycle,b$SEQN)),]
for(v in c('WTMEC4YR','SDMVSTRA','SDMVPSU','RIDRETH3')){
 x<-as.numeric(f[[v]]);y<-as.numeric(b[[v]]);cat(v,'NA pattern equal',identical(is.na(x),is.na(y)),'maxabs',max(abs(x-y),na.rm=TRUE),'maxrelative',max(abs(x-y)/pmax(1,abs(x)),na.rm=TRUE),'\n')
}
