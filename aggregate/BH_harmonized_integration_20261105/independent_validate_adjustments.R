Sys.setlocale('LC_CTYPE','English_United States.utf8')
path <- 'BH_harmonized_integration_20261105'
d <- read.csv(file.path(path,'ALL_RESULTS_HARMONIZED.csv'),fileEncoding='UTF-8-BOM',check.names=FALSE,stringsAsFactors=FALSE)
stopifnot(nrow(d)==966, length(unique(d$family))==135)
d$r_bh <- NA_real_; d$r_holm <- NA_real_
for (f in unique(d$family)) {
  ix <- which(d$family==f)
  stopifnot(all(d$m[ix]==length(ix)),all(is.finite(d$p_for_adjustment[ix])),all(d$p_for_adjustment[ix]>=0 & d$p_for_adjustment[ix]<=1))
  d$r_bh[ix] <- stats::p.adjust(d$p_for_adjustment[ix],method='BH')
  d$r_holm[ix] <- stats::p.adjust(d$p_for_adjustment[ix],method='holm')
}
stopifnot(max(abs(d$r_bh-d$p_BH))<1e-10,max(abs(d$r_holm-d$p_holm))<1e-10)
write.csv(d[,c('family','source','source_row','p_for_adjustment','r_bh','r_holm')],file.path(path,'INDEPENDENT_R_ADJUSTMENTS.csv'),row.names=FALSE,fileEncoding='UTF-8')
capture.output(sessionInfo(),file=file.path(path,'INDEPENDENT_R_SESSION.txt'))
cat('Independent R stats::p.adjust: records=',nrow(d),' families=',length(unique(d$family)),' maxBHerror=',max(abs(d$r_bh-d$p_BH)),' maxHolmerror=',max(abs(d$r_holm-d$p_holm)),'\n')
