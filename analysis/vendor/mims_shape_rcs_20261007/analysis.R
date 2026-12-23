source('@STAGE_ROOT@/fpc_mims_benchmark_20260929/benchmark_utils.R')
library(jsonlite);obj<-readRDS('@STAGE_ROOT@/bodycomp_extension_20261005/private_derived/stageA.rds');f<-obj$f;full<-obj$full;C<-obj$C;options(survey.lonely.psu='adjust',warn=1);data.table::setDTthreads(2)
dir.create('results',showWarnings=FALSE);dir.create('private_derived',showWarnings=FALSE,mode='0700')
if(file.exists('results/ANALYSIS_COMPLETE.json'))stop('Completed models frozen')
hashpaths<-c('@STAGE_ROOT@/bodycomp_extension_20261005/private_derived/stageA.rds','@STAGE_ROOT@/fpc_mims_benchmark_20260929/benchmark_utils.R','@CORE_STAGE@/data_derived/stage4_exposure/fpca_scores.csv','@STAGE_ROOT@/fpc_mims_benchmark_20260929/private_derived/benchmark_model_objects.rds','@STAGE_ROOT@/bodycomp_extension_20261005/results/nonlinearity_adjusted.csv','results/TECHNICAL_COMPLETE.json')
sha<-function(p)strsplit(system2('sha256sum',shQuote(p),stdout=TRUE),'[[:space:]]+')[[1]][1];hh<-vapply(hashpaths,sha,character(1));fwrite(data.table(path=hashpaths,sha256=hh),'results/model_input_hashes.csv')
stopifnot(degf(full)==32,nrow(f)==19151,sum(f$exposure_eligible)==1830,hh[3]=='3d277a686b57407f9c0eef5911efc06a4875a4841413929daf9ec2ff36140524')
assert_same_keys(f,full$variables);stopifnot(!anyDuplicated(paste(f$cycle,f$SEQN)))
for(v in c('WTMEC4YR','daily_mims_z','peak60_mims_z','daily_std1440_z','DXDTOPF','DXDTRPF','fmi','almi'))stopifnot(identical(as.numeric(f[[v]]),as.numeric(full$variables[[v]])))
tech<-fromJSON('results/TECHNICAL_COMPLETE.json');selected<-as.character(tech$selected_features)
stopifnot(identical(tech$status,'PASS'),tech$n==1830,length(selected)<=2,!anyDuplicated(selected),all(selected%in%c('lscale','lskew')))
replications<-list();frozen<-readRDS(hashpaths[4])
replicate_m2<-function(y,mask,prior,label){
 ds<-full[mask%in%TRUE,];m<-svyglm(benchmark_formula(y,C,'M2'),ds);model_sample_guard(m,ds,y);assert_same_keys(ds$variables,prior$survey.design$variables)
 stopifnot(ncol(model.matrix(m))==22L,qr(model.matrix(m))$rank==22L,m$df.residual==11,identical(names(coef(m)),names(coef(prior))),identical(dimnames(vcov(m)),dimnames(vcov(prior))))
 delta<-max(abs(coef(m)-coef(prior)),abs(vcov(m)-vcov(prior)));stopifnot(is.finite(delta),delta<1e-8)
 replications[[label]]<<-data.table(outcome=label,n=nrow(ds$variables),rank=22,residual_df=m$df.residual,max_coef_vcov_difference=delta,status='PASS')
}
wq<-function(x,w,p){o<-order(x);approx(cumsum(w[o])/sum(w),x[o],xout=p,rule=2,ties='ordered')$y}
rcs<-function(x,k){t<-function(a)pmax(a,0)^3;(t(x-k[1])-t(x-k[2])*(k[3]-k[1])/(k[3]-k[2])+t(x-k[3])*(k[2]-k[1])/(k[3]-k[2]))/(k[3]-k[1])^2}
curves<-tests<-knotsout<-audit<-coeff<-list();mods<-list()
run_rcs<-function(y,nm,mask,ex,Cextra=C,scenario='primary',other=NULL,volume='daily_mims_z'){
 ref<-f$exposure_eligible%in%TRUE;k<-wq(full$variables[[ex]][ref],f$WTMEC4YR[ref],c(.1,.5,.9));support<-wq(full$variables[[ex]][ref],f$WTMEC4YR[ref],c(.05,.95));stopifnot(all(diff(k)>0));dd<-full;dd$variables$rcs_nonlinear<-rcs(dd$variables[[ex]],k);ds<-dd[mask%in%TRUE,]
 terms<-unique(c(volume,'peak60_mims_z',ex,other));stopifnot(!all(c('daily_mims_z','daily_std1440_z')%in%terms))
 form<-as.formula(paste(y,'~',paste(c(Cextra,terms,'rcs_nonlinear'),collapse='+')));m<-svyglm(form,ds);mg<-model_sample_guard(m,ds,y);dg<-diagnose_model(m,ds);stopifnot(m$df.residual>0,dg$summary$rank==dg$summary$columns,dg$summary$condition<1e6)
 key<-paste(nm,ex,scenario);mods[[key]]<<-m;z<-coefficient_table(m);z[,`:=`(outcome=nm,exposure=ex,scenario=scenario,n=mg$n_actual)];coeff[[key]]<<-z;dg$summary[,`:=`(outcome=nm,exposure=ex,scenario=scenario)];audit[[key]]<<-dg$summary
 for(type in c('overall','nonlinear')){t<-as.data.table(wald_block(m,if(type=='overall')c(ex,'rcs_nonlinear')else'rcs_nonlinear'));t[,`:=`(outcome=nm,exposure=ex,scenario=scenario,test=type,n=mg$n_actual)];tests[[paste(key,type)]]<<-t}
 x<-seq(support[1],support[2],length.out=151);D<-cbind(x-k[2],rcs(x,k)-rcs(k[2],k));b<-coef(m)[c(ex,'rcs_nonlinear')];V<-vcov(m)[c(ex,'rcs_nonlinear'),c(ex,'rcs_nonlinear')];est<-as.vector(D%*%b);se<-sqrt(rowSums((D%*%V)*D));curves[[key]]<<-data.table(outcome=nm,exposure=ex,scenario=scenario,x=x,estimate=est,lower_95=est+qt(.025,m$df.residual)*se,upper_95=est+qt(.975,m$df.residual)*se,n=mg$n_actual,df=m$df.residual,reference=k[2]);knotsout[[key]]<<-data.table(outcome=nm,exposure=ex,scenario=scenario,knot10=k[1],knot50=k[2],knot90=k[3],support05=support[1],support95=support[2])
}
for(nm in c('total_fat','trunk_fat')){y<-if(nm=='total_fat')'DXDTOPF'else'DXDTRPF';mask<-f[[paste0('domain_',nm,'_cc')]]%in%TRUE;stopifnot(sum(mask)==if(nm=='total_fat')1496 else 1530)
 replicate_m2(y,mask,frozen[[paste('complete_case',nm)]][['M2']],nm)
 for(ex in c('daily_mims_z','peak60_mims_z'))run_rcs(y,nm,mask,ex)
 for(ex in c('daily_std1440_z','peak60_mims_z'))run_rcs(y,nm,mask,ex,scenario='wear_normalized',volume='daily_std1440_z')
}
# Shape outcome modelling only after the outcome-blind technical gate.
shape_co<-shape_jo<-shape_au<-list();shape_models<-list()
if(length(selected)){
 p<-fread('private_derived/person_shape.csv');idx<-match(paste(p$cycle,p$SEQN),paste(f$cycle,f$SEQN));stopifnot(!anyNA(idx),length(idx)==1830,setequal(idx,which(f$exposure_eligible)),!anyDuplicated(idx));norm<-list()
 for(v in selected){z<-weighted_standardize(p[[v]],f$WTMEC4YR[idx]);full$variables[[paste0(v,'_z')]]<-NA_real_;full$variables[[paste0(v,'_z')]][idx]<-z$z;norm[[v]]<-data.table(feature=v,mean=z$mean,sd=z$sd)};fwrite(rbindlist(norm),'results/shape_standardization.csv');st<-paste0(selected,'_z')
 for(y in c('fmi','almi')){mask<-f[[paste0('ok_',y)]]%in%TRUE&f$main_covariates_complete_encoded%in%TRUE
  stopifnot(sum(mask)==if(y=='fmi')1494 else 1501);replicate_m2(y,mask,obj$models[[paste(y,'primary')]][['M2']],y)
  for(scenario in c('primary','wear_normalized','exclude_extreme','allometric')){mmask<-mask;if(scenario=='exclude_extreme')mmask<-mask&rowSums(abs(as.matrix(f[,..fpc_terms]))>4,na.rm=TRUE)==0;ds<-full[mmask,];yy<-if(scenario=='allometric')if(y=='fmi')'logfat'else'logalm'else y;Cc<-if(scenario=='allometric')paste(C,'+logheight')else C;vol<-if(scenario=='wear_normalized')'daily_std1440_z'else'daily_mims_z'
   form0<-benchmark_formula(yy,Cc,'M2',vol);form1<-update(form0,paste('.~.+',paste(st,collapse='+')));m0<-svyglm(form0,ds);m1<-svyglm(form1,ds);g<-model_sample_guard(m1,ds,yy);model_sample_guard(m0,ds,yy);dg<-diagnose_model(m1,ds);stopifnot(m1$df.residual>0,dg$summary$rank==dg$summary$columns,dg$summary$condition<1e6);z<-coefficient_table(m1);z[,`:=`(outcome=y,scenario=scenario,n=g$n_actual)];shape_co[[paste(y,scenario)]]<-z;t<-as.data.table(wald_block(m1,st));t[,`:=`(outcome=y,scenario=scenario,n=g$n_actual)];shape_jo[[paste(y,scenario)]]<-t;dg$summary[,`:=`(outcome=y,scenario=scenario,delta_r2=weighted_r2_in_sample-diagnose_model(m0,ds)$summary$weighted_r2_in_sample)];shape_au[[paste(y,scenario)]]<-dg$summary;shape_models[[paste(y,scenario)]]<-m1
  }
 }
 # One preordered accepted shape RCS for primary FMI, all other features linear.
 preferred<-if('lskew'%in%selected)'lskew_z'else'lscale_z';run_rcs('fmi','fmi_shape',f$ok_fmi%in%TRUE&f$main_covariates_complete_encoded%in%TRUE,preferred,scenario='shape_exploratory',other=st)
 sc<-rbindlist(shape_co);sj<-rbindlist(shape_jo);sj[,p_holm2:=NA_real_];sj[scenario=='primary',p_holm2:=p.adjust(p_raw,'holm')];sc[,p_bh_shapes:=NA_real_];sc[scenario=='primary'&term%in%st,p_bh_shapes:=p.adjust(p_raw,'BH')];fwrite(sc,'results/shape_coefficients.csv');fwrite(sj,'results/shape_joint_tests.csv');fwrite(rbindlist(shape_au),'results/shape_model_audit.csv');saveRDS(shape_models,'private_derived/shape_models.rds')
}
tt<-rbindlist(tests);tt[,p_bh_new4:=NA_real_]
new4<-tt[scenario=='primary'&test=='nonlinear'];expected_new<-CJ(outcome=c('total_fat','trunk_fat'),exposure=c('daily_mims_z','peak60_mims_z'))
stopifnot(nrow(new4)==4L,!anyDuplicated(paste(new4$outcome,new4$exposure)),setequal(paste(new4$outcome,new4$exposure),paste(expected_new$outcome,expected_new$exposure)),all(is.finite(new4$p_raw)),all(new4$p_raw>=0&new4$p_raw<=1))
tt[scenario=='primary'&test=='nonlinear',p_bh_new4:=p.adjust(p_raw,'BH')]
old<-fread(hashpaths[5]);expected_old<-CJ(outcome=c('fmi','almi','logvat','ag'),exposure=c('daily_mims_z','peak60_mims_z'))
stopifnot(nrow(old)==8L,!anyDuplicated(paste(old$outcome,old$exposure)),setequal(paste(old$outcome,old$exposure),paste(expected_old$outcome,expected_old$exposure)),all(is.finite(old$p_raw)),all(old$p_raw>=0&old$p_raw<=1),all(old$numerator_df==1L),all(old$status=='ESTIMABLE'))
both<-rbindlist(list(old[,.(outcome,exposure,p_raw,origin='existing_bodycomp8')],new4[,.(outcome,exposure,p_raw,origin='new_percentage4')]));stopifnot(nrow(both)==12);both[,p_bh12:=p.adjust(p_raw,'BH')]
fwrite(rbindlist(replications),'results/frozen_M2_replication.csv');fwrite(both,'results/RCS_nonlinearity_combined12.csv');fwrite(tt,'results/RCS_tests.csv');fwrite(rbindlist(curves),'results/RCS_curves.csv');fwrite(rbindlist(knotsout),'results/RCS_knots.csv');fwrite(rbindlist(audit),'results/RCS_model_audit.csv');fwrite(rbindlist(coeff),'results/RCS_coefficients.csv');saveRDS(mods,'private_derived/RCS_models.rds');saveRDS(list(full=full,f=f,C=C,selected=selected),'private_derived/model_frame.rds');stopifnot(identical(hh,vapply(hashpaths,sha,character(1))));capture.output(sessionInfo(),file='results/sessionInfo.txt');write_json(list(status='PASS',selected_features=selected,shape_health_performed=length(selected)>0,rcs_primary_curves=4,raw_input_unchanged=TRUE),'results/ANALYSIS_COMPLETE.json',auto_unbox=TRUE,pretty=TRUE)
