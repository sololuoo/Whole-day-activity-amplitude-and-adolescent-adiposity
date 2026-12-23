suppressPackageStartupMessages({library(mice);library(jsonlite);library(data.table)})
o<-readRDS('private_derived/frame.rds');out<-list()
for(nm in names(o$ys)){
 imp<-readRDS(paste0('private_derived/MI_',nm,'.rds'))
 nonempty<-imp$method[nzchar(imp$method)];missing<-colSums(is.na(imp$data))
 stopifnot(setequal(names(nonempty),c('INDFMPIR','household_education_f')),all(names(missing)[missing>0]%in%names(nonempty)))
 out[[nm]]<-list(n=nrow(imp$data),m=imp$m,iterations=imp$iteration,methods=as.list(nonempty),missing_counts=as.list(missing[missing>0]),logged_event_count=if(is.null(imp$loggedEvents))0L else nrow(imp$loggedEvents),logged_event_outputs=if(is.null(imp$loggedEvents))list()else as.list(unique(imp$loggedEvents$out)))
}
write_json(out,'results/MI_ACTUAL_OBJECT_AUDIT.json',pretty=TRUE,auto_unbox=TRUE)
