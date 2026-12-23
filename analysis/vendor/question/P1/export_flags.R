# A minimal broker: RDS cannot project columns during decoding.
args<-commandArgs(TRUE); output<-args[1]
source_path<-'@CORE_STAGE@/data_derived/stage5_domains/mec_stage5_analysis_frame.rds'
stopifnot(!file.exists(output))
allowed<-c('cycle','SEQN','domain_total_fat','domain_trunk_fat')
x<-readRDS(source_path)
stopifnot(all(allowed %in% names(x)))
x<-as.data.frame(x)[,allowed,drop=FALSE]
stopifnot(nrow(x)==19151,!anyDuplicated(x[c('cycle','SEQN')]))
for(v in allowed[3:4])stopifnot(is.logical(x[[v]]),!anyNA(x[[v]]))
write.csv(x,output,row.names=FALSE)
definition_path<-'@CORE_STAGE@/scripts/21_build_stage5_analysis_domains.R'
paths<-c(source_path,definition_path,output)
hashes<-vapply(paths,function(p)strsplit(system2('sha256sum',shQuote(p),stdout=TRUE),' ')[[1]][1],character(1))
jsonlite::write_json(list(files=data.frame(path=paths,sha256=hashes),columns=allowed,n=nrow(x),broker_RDS_materialization=TRUE,outcome_values_exported=FALSE),paste0(output,'.provenance.json'),pretty=TRUE,auto_unbox=TRUE)
cat('MINIMAL_FLAG_EXPORT_COMPLETE n=19151 outcome_values_exported=0\n')
