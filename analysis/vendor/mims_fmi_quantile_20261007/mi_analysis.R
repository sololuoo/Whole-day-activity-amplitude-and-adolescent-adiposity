.libPaths(c('@STAGE_ROOT@/mims_fmi_quantile_20261007/r_library',.libPaths()))
source('qr_functions.R');source('@STAGE_ROOT@/fpc_mims_benchmark_20260929/benchmark_utils.R');suppressPackageStartupMessages(library(mice));options(survey.lonely.psu='adjust',warn=1);data.table::setDTthreads(1)
stopifnot(file.exists('results/PRIMARY_COMPLETE.json'));if(file.exists('results/MI_COMPLETE.json'))stop('MI QR completed: frozen outputs')
input<-fread('results/input_hashes_before.csv');sha<-function(p)strsplit(system2('sha256sum',shQuote(p),stdout=TRUE),'[[:space:]]+')[[1]][1];stopifnot(identical(input$sha256,vapply(input$path,sha,character(1),USE.NAMES=FALSE)))
obj<-readRDS(input$path[1]);f<-obj$f;full<-obj$full;C<-obj$C;imp<-readRDS(input$path[2]);repfull<-readRDS('private_derived/full_replicate_design.rds');mask<-f$ok_fmi%in%TRUE;idx<-which(mask);ds<-full[mask,];W<-weights(repfull[mask,],type='analysis')[,1:399,drop=FALSE];w<-weights(ds)
stopifnot(length(idx)==1628,imp$m==40,nrow(imp$data)==1628,repfull$mse,ncol(W)==399,all(is.finite(W)),all(W>=0))
assert_same_keys(f[idx,],ds$variables)
key_pass<-identical(paste(f$cycle[idx],f$SEQN[idx]),paste(ds$variables$cycle,ds$variables$SEQN));stopifnot(key_pass)
for(v in c('fmi','daily_mims_z','peak60_mims_z'))stopifnot(identical(as.numeric(imp$data[[v]]),as.numeric(ds$variables[[v]])),all(is.finite(ds$variables[[v]])))
stopifnot(setequal(names(imp$method)[imp$method!=''],c('INDFMPIR','household_education_f')))
scale399<-repfull$scale*998/398;rscales399<-repfull$rscales[1:399];signature<-paste(c(input$sha256,vapply(c('qr_functions.R','mi_analysis.R','private_derived/full_replicate_design.rds'),sha,character(1)),'m40-B399-tau.25-.5-.75'),collapse=':')
one_mi<-function(i){
 cache<-paste0('private_derived/MI_qr_',i,'.rds')
 if(file.exists(cache)){r<-readRDS(cache);stopifnot(identical(r$signature,signature),length(r$theta)==6,identical(dim(r$V),c(6L,6L)),all(is.finite(r$theta)),all(is.finite(r$V)),r$audit$n==1628,r$audit$rank==22,r$audit$df==11,r$audit$replicates_success==399);return(r)}
 zi<-mice::complete(imp,i);d<-ds$variables
 for(v in c('fmi','daily_mims_z','peak60_mims_z'))stopifnot(identical(as.numeric(zi[[v]]),as.numeric(d[[v]])))
 for(v in c('INDFMPIR','household_education_f')){obs<-!is.na(d[[v]]);stopifnot(identical(as.character(zi[[v]][obs]),as.character(d[[v]][obs])))}
 d$INDFMPIR<-zi$INDFMPIR;d$household_education_f<-factor(zi$household_education_f,levels=levels(ds$variables$household_education_f));stopifnot(!anyNA(d$INDFMPIR),!anyNA(d$household_education_f),all(d$INDFMPIR>=0&d$INDFMPIR<=5))
 form<-benchmark_formula('fmi',C,'M2');mf<-model.frame(form,d,na.action=na.fail);X<-model.matrix(form,mf);y<-model.response(mf);stopifnot(nrow(X)==1628,ncol(X)==22,qr(X)$rank==22)
 df<-min(degf(full),degf(ds))-ncol(X)+1;stopifnot(df==11)
 point<-fit_qr(X,y,w,compare=TRUE);stopifnot(point$ok);reps<-run_replicates(X,y,W,workers=1,label=paste0('MI_',i));ix<-exposure_indices(point$coef);stopifnot(length(ix)==6)
 theta<-point$coef[ix];V<-joint_cov(reps$coef[,ix,drop=FALSE],theta,scale399,rscales399)
 audit<-data.table(imputation=i,n=nrow(X),rank=ncol(X),df=df,condition=kappa(X*sqrt(w/mean(w)),exact=TRUE),point_solver_gap=point$max_objective_gap,replicates_success=sum(reps$audit$ok),key_pass=key_pass,outcome_imputed=FALSE,exposures_imputed=FALSE)
 r<-list(theta=theta,V=V,df=df,audit=audit,crossing=crossing(X,point$coef,w),signature=signature);saveRDS(r,cache);cat('MI',i,'completed399replicates\n');r
}
mods<-parallel::mclapply(1:40,one_mi,mc.cores=8,mc.preschedule=FALSE)
stopifnot(all(vapply(mods,function(x)is.list(x)&&!is.null(x$theta),logical(1))))
Q<-do.call(rbind,lapply(mods,'[[','theta'));theta<-colMeans(Q);names(theta)<-colnames(Q);U<-Reduce('+',lapply(mods,'[[','V'))/40;B<-cov(Q);T<-U+(1+1/40)*B
pool_scalar<-function(L){
 estimate<-drop(L%*%theta);u<-diag(L%*%U%*%t(L));b<-diag(L%*%B%*%t(L));total<-u+(1+1/40)*b;lambda<-pmax(0,pmin(1,(1+1/40)*b/total));old<-ifelse(lambda<1e-14,Inf,39/lambda^2);observed<-((11+1)/(11+3))*11*(1-lambda);df<-1/(1/old+1/observed);se<-sqrt(total)
 data.table(estimate=estimate,se=se,lower_95=estimate+qt(.025,df)*se,upper_95=estimate+qt(.975,df)*se,p_raw=2*pt(-abs(estimate/se),df),df=df,missing_information=lambda,within_variance=u,between_variance=b,scenario='MI40',n=1628,B=399,status='APPROXIMATE_MI_SENSITIVITY')
}
co<-pool_scalar(diag(length(theta)));co[,`:=`(term=sub('@.*','',names(theta)),tau=as.numeric(sub('.*@','',names(theta))),p_holm6=p.adjust(p_raw,'holm'))]
L<-contrast_matrix(theta);ct<-pool_scalar(L);ct[,`:=`(term=rownames(L),contrast='Q75_minus_Q25',p_holm2=p.adjust(p_raw,'holm'))]
fwrite(co,'results/MI_quantile_coefficients.csv');fwrite(ct,'results/MI_quantile_heterogeneity.csv');fwrite(rbindlist(lapply(mods,'[[','audit')),'results/MI_model_audit.csv')
cr<-rbindlist(lapply(seq_along(mods),function(i){d<-copy(mods[[i]]$crossing);d[,imputation:=i];d}));fwrite(cr,'results/MI_quantile_crossing.csv')
for(nm in c('U','B','T'))fwrite(data.table(coefficient=names(theta),get(nm),check.names=FALSE),paste0('results/MI_covariance_',nm,'.csv'))
saveRDS(list(theta=theta,U=U,B=B,T=T,models=mods),'private_derived/MI_pooled.rds');stopifnot(identical(input$sha256,vapply(input$path,sha,character(1),USE.NAMES=FALSE)))
capture.output(sessionInfo(),file='results/sessionInfo_MI.txt');write_json(list(status='PASS',m=40,B=399,successful_replicate_fits=40*399,observed_DXA_imputed=FALSE,exposures_imputed=FALSE,interpretation='APPROXIMATE_MI_SENSITIVITY',max_crossing_weight_fraction=max(cr$weighted_fraction)),'results/MI_COMPLETE.json',auto_unbox=TRUE,pretty=TRUE)
