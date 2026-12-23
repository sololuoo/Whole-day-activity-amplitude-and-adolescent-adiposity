suppressPackageStartupMessages({library(survey);library(splines);library(data.table)})
options(survey.lonely.psu='adjust',survey.adjust.domain.lonely=FALSE)
o<-readRDS('private_derived/frame.rds');f<-o$f;ds<-svydesign(ids=~SDMVPSU,strata=~SDMVSTRA,weights=~WTMEC4YR,nest=TRUE,data=f)
out<-slopes<-list()
for(nm in names(o$ys)){
 d<-f[o$masks[[nm]],];w<-d$WTMEC4YR
 for(adjust in c('D',paste0(o$C,'+D'))){X<-model.matrix(as.formula(paste('~',adjust)),d);rP<-lm.wfit(X,d$P,w)$residuals;rS<-lm.wfit(X,d$S,w)$residuals
 out[[paste(nm,adjust)]]<-data.table(outcome=nm,adjustment=if(adjust=='D')'Daily only'else'C + Daily',partial_correlation=sum(w*rP*rS)/sqrt(sum(w*rP^2)*sum(w*rS^2)),n=nrow(d))}
 # Interpret the already specified S-by-cycle interaction; no new hypothesis test.
 m<-svyglm(as.formula(paste(o$ys[nm],'~',o$C,'+D+P+S+S:cycle_f')),ds[o$masks[[nm]],],na.action=na.fail)
 it<-grep('S:cycle_f|cycle_f.*:S',names(coef(m)),value=TRUE);stopifnot(length(it)==1)
 for(cyc in c('2011-2012','2013-2014')){L<-setNames(rep(0,length(coef(m))),names(coef(m)));L['S']<-1;if(cyc=='2013-2014')L[it]<-1
 b<-sum(L*coef(m));se<-sqrt(drop(t(L)%*%vcov(m)%*%L));slopes[[paste(nm,cyc)]]<-data.table(outcome=nm,cycle=cyc,estimate=b,lower_95=b-qt(.975,m$df.residual)*se,upper_95=b+qt(.975,m$df.residual)*se,df=m$df.residual,interpretation='Conditional S slope from prespecified interaction model; pointwise CI; no new P-value family')}
}
fwrite(rbindlist(out),'results/conditional_peak_share_correlations.csv');fwrite(rbindlist(slopes),'results/share_cycle_slopes.csv')
