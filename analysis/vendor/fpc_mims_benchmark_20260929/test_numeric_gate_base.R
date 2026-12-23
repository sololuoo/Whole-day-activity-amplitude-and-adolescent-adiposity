# Isolate the real numerical-guard function; no local survey package is needed.
for(e in parse('benchmark_utils.R')) if(is.call(e)&&identical(e[[1]],as.name('<-'))&&as.character(e[[2]])=='wald_block') eval(e)
set.seed(13);d<-data.frame(x=rnorm(100),y=rnorm(100));m<-lm(y~x,d)
got<-try(wald_block(m,'x',condition_limit=.5),silent=TRUE)
if(inherits(got,'try-error'))stop('ASSERTION: numerical guard not implemented')
stopifnot(is.na(got$p_raw),got$status=='WITHHELD_NUMERIC_INSTABILITY')
cat('BASE_NUMERIC_GUARD_PASS\n')
