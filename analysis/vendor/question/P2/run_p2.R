suppressPackageStartupMessages({library(survey);library(splines);library(jsonlite)})
args<-commandArgs(TRUE);out<-args[1]
root<-'@HISTORY_STAGE@/question_led_successor_v1'
source(file.path(root,'P2/p2_core.R'))
stopifnot(startsWith(out,paste0(root,'/P2/run_')), !dir.exists(out))
dir.create(out);start<-Sys.time();options(survey.lonely.psu='adjust',survey.adjust.domain.lonely=FALSE)
inputs<-c(frame=file.path(root,'P1/run_20260922a/server_only_design_frame.csv'),
 outcome='@CORE_STAGE@/data_derived/stage5_domains/mec_stage5_analysis_frame.rds',
 old=file.path(root,'P0/run_20260922a/server_only_design_frame.csv'),
 knots=file.path(root,'P1/run_20260922a/df_provenance.json'),
 s20='@HISTORY_STAGE@/.worktrees/transparent-feature-discovery/results/stage10/f3r_analysis_population.csv')
hashes<-c('3f061e3c40f8560e4e1630409fc0f7be5b4b9eb962534f2d2c3702ac0d801ea0','d27c881bfd48384dd4fe77a5f509e5ca0cb6e8bd4f356ab65594673ae61833e4','ccc84b4d573c840f34b2b473a99dad38c1fe17ec5af24660132910541285c7de','0dfd50e36f0cb081a0be71be73d51a81441e3f74b8409fc1128d6540c3dac0de','62a97d91befbcc442edee5bc81bc01318220eea3fb4991c1581929d3828bb4f9')
for(i in seq_along(inputs))guard(inputs[i],hashes[i])
write_json(data.frame(path=inputs,sha256=hashes),file.path(out,'input_manifest.json'),pretty=TRUE)
d<-read.csv(inputs['frame']);key<-function(x)paste(x$cycle,x$SEQN,sep=':');stopifnot(nrow(d)==19151,!anyDuplicated(key(d)))
ys<-readRDS(inputs['outcome']);ys<-as.data.frame(ys)[,c('cycle','SEQN','DXDTOPF','DXDTRPF')];stopifnot(!anyDuplicated(key(ys)))
j<-match(key(d),key(ys));stopifnot(!anyNA(j));for(y in c('DXDTOPF','DXDTRPF'))d[[y]]<-ys[[y]][j];rm(ys)
old<-read.csv(inputs['old']);j<-match(key(d),key(old));stopifnot(!anyNA(j))
for(v in c('domain_total_fat_complete_case','domain_trunk_fat_complete_case'))d[[paste0(v,'_old')]]<-old[[v]][j]
roster<-read.csv(inputs['s20']);roster<-roster[roster$record_type=='participant'&is.finite(roster$SEQN)&!is.na(roster$in_s20),c('cycle','SEQN','in_s20')]
stopifnot(!anyDuplicated(key(roster)));d$in_s20<-key(d)%in%key(roster[roster$in_s20%in%c(TRUE,1,'True','TRUE'),]);stopifnot(sum(d$in_s20)==1768)
stopifnot(all(is.finite(d$WTMEC4YR)),all(d$WTMEC4YR>0),all(d$cycle%in%c('G','H')))
d$sex_f<-factor(d$RIAGENDR,levels=1:2);d$race_f<-factor(d$RIDRETH3,levels=c(1,2,3,4,6,7));d$season_f<-factor(d$RIDEXMON,levels=1:2);d$cycle_f<-factor(d$cycle,levels=c('G','H'))
d$stratum_key<-interaction(d$cycle,d$SDMVSTRA,drop=TRUE);d$psu_key<-interaction(d$cycle,d$SDMVSTRA,d$SDMVPSU,drop=TRUE)
knots<-read_json(inputs['knots'],simplifyVector=TRUE)$knots
for(v in names(knots))d[[paste0(v,'_curve')]]<-rcs(d[[v]],knots[[v]])
req<-c('quantity_z','intensity_gradient_z','M60_z','TAIL_SHARE30_raw','DAY_SD_M60_raw','valid_days','mean_wake','age_years_exam','RIAGENDR','RIDRETH3','INDFMPIR','RIDEXMON')
cc<-complete.cases(d[,req])&apply(d[,req],1,function(z)all(is.finite(z)))
stopifnot(all(d$age_years_exam[cc]>=12 & d$age_years_exam[cc]<20))
des<-svydesign(ids=~psu_key,strata=~stratum_key,weights=~WTMEC4YR,data=d,nest=TRUE)
saveRDS(d,file.path(out,'server_only_model_frame.rds'))
models<-list();coefrows<-list();tests<-list();diagrows<-list();scales<-list();influence<-list();flows<-list();warnings_log<-list()
terms_fixed<-c('TAIL_SHARE30_raw','DAY_SD_M60_raw')
for(y in c('DXDTOPF','DXDTRPF')){
 dom<-if(y=='DXDTOPF')'domain_total_fat_complete_case' else 'domain_trunk_fat_complete_case'
 primary<-cc & d[[dom]]==1;stopifnot(sum(primary)==if(y=='DXDTOPF')1498 else 1532)
 stopifnot(all(is.finite(d[[y]][primary])),all(d[[y]][primary]>=0&d[[y]][primary]<=100))
 qlist<-lapply(terms_fixed,function(v)wquant(d[[v]][primary],d$WTMEC4YR[primary],c(.25,.75)));names(qlist)<-terms_fixed
 for(v in terms_fixed)scales[[length(scales)+1]]<-data.frame(outcome=y,term=v,q25=qlist[[v]][1],q75=qlist[[v]][2],physical_q25=if(v=='DAY_SD_M60_raw')expm1(qlist[[v]][1]) else qlist[[v]][1],physical_q75=if(v=='DAY_SD_M60_raw')expm1(qlist[[v]][2]) else qlist[[v]][2])
 for(scenario in c('main','no_opportunity','old_complete','days_ge5','s20')){
  keep<-primary
  if(scenario=='old_complete')keep<-keep&d[[paste0(dom,'_old')]]==1
  if(scenario=='days_ge5')keep<-keep&d$valid_days>=5
  if(scenario=='s20')keep<-keep&d$in_s20
  if(scenario=='old_complete')stopifnot(sum(keep)==if(y=='DXDTOPF')1476 else 1510)
  dd<-des[keep,];dat<-d[keep,];ddf<-degf(dd)
  flows[[length(flows)+1]]<-data.frame(outcome=y,scenario=scenario,n=sum(keep),G=sum(keep&d$cycle=='G'),H=sum(keep&d$cycle=='H'),psu=length(unique(dat$psu_key)),strata=length(unique(dat$stratum_key)),design_df=ddf)
  for(shape in c('linear','flex'))for(mod in if(scenario=='main')c('B','A','R','J','A_cycle','R_cycle') else c('B','A','R','J')){
   id<-paste(y,scenario,shape,mod,sep='__');form<-make_formula(y,shape,mod,scenario!='no_opportunity')
   X<-model.matrix(form,dat);rank<-qr(X)$rank;df<-ddf+1-rank
   stopifnot(nrow(X)==sum(keep),all(is.finite(X)),rank==ncol(X),df>=10)
   ww<-character();fit<-withCallingHandlers(svyglm(form,dd,family=gaussian(),na.action=na.fail),warning=function(w){ww<<-c(ww,conditionMessage(w));invokeRestart('muffleWarning')})
   stopifnot(fit$df.residual==df,all(is.finite(coef(fit))),all(is.finite(vcov(fit))))
   if(length(ww))warnings_log[[id]]<-ww
   models[[id]]<-fit
   for(v in names(coef(fit))){r<-term_stats(coef(fit)[v],sqrt(vcov(fit)[v,v]),df);coefrows[[length(coefrows)+1]]<-cbind(data.frame(id=id,outcome=y,scenario=scenario,shape=shape,model=mod,term=v,scale='native',scale_value=1,df=df,n=sum(keep)),r)}
   report_terms<-intersect(c(terms_fixed,paste0(terms_fixed,':cycle_fH'),paste0('cycle_fH:',terms_fixed)),names(coef(fit)))
   for(v in report_terms)for(scl in c('IQR',if(base_indicator(v)=='TAIL_SHARE30_raw')'per_0.01' else 'per_log_unit')){
    base_term<-base_indicator(v)
    fac<-if(scl=='IQR')diff(qlist[[base_term]]) else if(scl=='per_0.01').01 else 1
    coefrows[[length(coefrows)+1]]<-cbind(data.frame(id=id,outcome=y,scenario=scenario,shape=shape,model=mod,term=v,scale=scl,scale_value=fac,df=df,n=sum(keep)),term_stats(coef(fit)[v],sqrt(vcov(fit)[v,v]),df,fac))
   }
   tested<-switch(mod,B=character(),A=terms_fixed[1],R=terms_fixed[2],J=terms_fixed,A_cycle=interaction_name(names(coef(fit)),terms_fixed[1]),R_cycle=interaction_name(names(coef(fit)),terms_fixed[2]))
   if(length(tested)){
    type<-if(mod=='J')'joint' else if(grepl('_cycle',mod))'interaction' else 'single'
    family<-paste(scenario,shape,type,sep='__')
    tests[[length(tests)+1]]<-cbind(data.frame(id=id,outcome=y,scenario=scenario,shape=shape,model=mod,family=family,terms=paste(tested,collapse='+')),wald_block(fit,tested))
   }
   cis<-condition_index(X);ciw<-condition_index(X,dat$WTMEC4YR);res<-as.numeric(residuals(fit));skew<-mean((res-mean(res))^3)/sd(res)^3
   maxchange<-NA_real_;nfail<-NA_integer_;attempts<-0L
   if(scenario=='main'&&mod%in%c('A','R','J')){
    sel<-intersect(terms_fixed,names(coef(fit)));se<-sqrt(diag(vcov(fit)))[sel];attempts<-length(unique(dat$psu_key));changes<-numeric()
    for(g in unique(dat$psu_key)){
     take<-dat$psu_key!=g
     # Gaussian identity coefficients exactly equal survey-weighted least squares.
     # Only coefficients are used: no deletion-specific SE/df inference.
     ff<-tryCatch(lm.wfit(X[take,,drop=FALSE],dat[[y]][take],dat$WTMEC4YR[take]),error=function(e)e)
     ok<-!inherits(ff,'error')&&ff$rank==ncol(X)&&all(is.finite(ff$coefficients))
     change<-if(ok)max(abs((ff$coefficients[sel]-coef(fit)[sel])/se)) else NA_real_
     changes<-c(changes,change)
     influence[[length(influence)+1]]<-data.frame(id=id,deleted_psu=as.character(g),success=ok,max_standardized_change=change,reason=if(ok)'' else 'FAILED_REFIT')
    }
    nfail<-sum(!is.finite(changes));maxchange<-if(nfail)NA_real_ else max(changes)
   }
   diagrows[[length(diagrows)+1]]<-data.frame(id=id,outcome=y,scenario=scenario,shape=shape,model=mod,n=sum(keep),rank=rank,design_df=ddf,residual_df=df,condition_index=cis,weighted_condition_index=ciw,residual_skewness=skew,lopsu_attempts=attempts,lopsu_failed=nfail,max_lopsu_change=maxchange,condition_pass=cis<30,influence_pass=if(attempts) is.finite(maxchange)&&maxchange<1 else NA)
   cat('MODEL_COMPLETE',id,'n',sum(keep),'df',df,'\n')
  }
 }
}
stopifnot(length(models)==88)
tr<-do.call(rbind,tests);tr$q<-NA_real_
for(fam in unique(tr$family)){j<-tr$family==fam;expected<-if(grepl('joint$',fam))2 else 4;stopifnot(sum(j)==expected);tr$q[j]<-bh_fixed(tr$p[j])}
write.csv(do.call(rbind,coefrows),file.path(out,'coefficients.csv'),row.names=FALSE)
write.csv(tr,file.path(out,'tests_all_families.csv'),row.names=FALSE)
write.csv(do.call(rbind,diagrows),file.path(out,'diagnostics.csv'),row.names=FALSE)
write.csv(do.call(rbind,scales),file.path(out,'effect_scales.csv'),row.names=FALSE)
write.csv(do.call(rbind,flows),file.path(out,'sample_flow.csv'),row.names=FALSE)
write.csv(do.call(rbind,influence),file.path(out,'psu_influence.csv'),row.names=FALSE)
saveRDS(models,file.path(out,'server_only_models.rds'));capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
write_json(warnings_log,file.path(out,'warnings.json'),pretty=TRUE)
write_json(list(status='P2_COMPUTED_REVIEW_REQUIRED',models=length(models),hypothesis_tests=nrow(tr),influence_refits=length(influence),source_inputs_unchanged=all(vapply(seq_along(inputs),function(i)identical(sha(inputs[i]),hashes[i]),logical(1))),P3_started=FALSE,elapsed_seconds=as.numeric(difftime(Sys.time(),start,units='secs'))),file.path(out,'audit.json'),pretty=TRUE,auto_unbox=TRUE,digits=17)
cat('P2_COMPLETE_REVIEW_REQUIRED\n')
