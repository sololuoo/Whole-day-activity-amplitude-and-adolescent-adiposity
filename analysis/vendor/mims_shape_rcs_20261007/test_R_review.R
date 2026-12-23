# Synthetic-only checks: never source analysis.R or load private data.
expr<-parse('analysis.R');e<-new.env(parent=baseenv())
e$approx<-stats::approx;e$as.formula<-stats::as.formula
for(z in expr)if(is.call(z)&&identical(z[[1]],as.name('<-'))&&as.character(z[[2]])%in%c('wq','rcs','run_rcs'))eval(z,e)
e$C<-'age';e$f<-list(exposure_eligible=rep(TRUE,100),WTMEC4YR=rep(1,100))
e$full<-structure(list(variables=data.frame(daily_mims_z=seq(-2,2,length.out=100),daily_std1440_z=seq(-1.8,1.8,length.out=100),peak60_mims_z=seq(-1,1,length.out=100))),class='mock_design')
e$`[.mock_design`<-function(x,i,j,drop=FALSE)x
e$svyglm<-function(form,ds){e$captured<-form;stop('FORMULA_CAPTURED')}
for(ex in c('daily_std1440_z','peak60_mims_z')){
 msg<-tryCatch({e$run_rcs('y','test',rep(TRUE,100),ex,scenario='wear_normalized',volume='daily_std1440_z');'UNEXPECTED'},error=function(err)conditionMessage(err))
 stopifnot(msg=='FORMULA_CAPTURED');terms<-all.vars(e$captured)
 stopifnot('daily_std1440_z'%in%terms,'peak60_mims_z'%in%terms,!'daily_mims_z'%in%terms,'rcs_nonlinear'%in%terms)
}
k<-c(-1,0,1);x<-seq(-2,2,length.out=51);D<-cbind(x-k[2],e$rcs(x,k)-e$rcs(k[2],k));V<-matrix(c(2,.7,.7,1),2)
vfast<-rowSums((D%*%V)*D);vslow<-apply(D,1,function(d)as.numeric(t(d)%*%V%*%d))
stopifnot(max(abs(vfast-vslow))<1e-12,all(vfast>=0),all(D[x==0,]==0),vfast[x==0]==0)
# Three-knot RCS is linear above the last knot and flat below the first.
tail<-e$rcs(c(2,3,4),k);stopifnot(abs(diff(tail)[1]-diff(tail)[2])<1e-10,all(e$rcs(c(-4,-3,-2),k)==0))
cat('SYNTHETIC_REVIEW_PASS: wear volume replacement; covariance contrast; reference; RCS tails\n')
