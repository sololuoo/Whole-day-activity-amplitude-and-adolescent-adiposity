# Existing aggregate calculations extracted from vendor body figures.R lines 8-13.
# No outcome fitting and no new correction family.
args<-commandArgs(TRUE);source(args[1])
readboth<-function(nm)rbindlist(lapply(c('A','B'),function(s)fread(paste0('results/stage',s,'/',nm))),fill=TRUE)
cc<-readboth('coefficients.csv');jj<-readboth('joint_tests.csv');nt<-readboth('rcs_nonlinearity.csv')
terms<-c('daily_mims_z','peak60_mims_z');z<-cc[scenario=='primary'&model=='M2'&term%in%terms];cond<-cc[scenario=='total_fat_conditioned'&model=='M2'&term%in%terms]
stopifnot(nrow(z)==8L,nrow(cond)==4L,nrow(nt)==8L)
z[,p_bh8:=p.adjust(p_raw,'BH')];cond[,p_bh4:=p.adjust(p_raw,'BH')];all<-rbindlist(list(z,cond),fill=TRUE);all[,p_bh12:=p.adjust(p_raw,'BH')];fwrite(all,'results/key_conventional_effects_adjusted.csv')
jp<-jj[scenario=='primary'];jc<-jj[scenario=='total_fat_conditioned'];stopifnot(nrow(jp)==4L,nrow(jc)==2L)
jp[,p_holm4:=p.adjust(p_raw,'holm')];jc[,p_holm2:=p.adjust(p_raw,'holm')];jall<-rbindlist(list(jp,jc),fill=TRUE);jall[,p_holm6:=p.adjust(p_raw,'holm')];fwrite(jall,'results/key_fpc_increment_adjusted.csv')
nt[,p_bh8:=p.adjust(p_raw,'BH')];fwrite(nt,'results/nonlinearity_adjusted.csv')
