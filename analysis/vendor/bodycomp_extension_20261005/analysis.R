args<-commandArgs(TRUE);stage<-if(length(args))args[1]else'A'
stopifnot(stage%in%c('A','B'))
src<-'@CORE_STAGE@'
bench<-'@STAGE_ROOT@/fpc_mims_benchmark_20260929'
source(file.path(bench,'benchmark_utils.R'));source(file.path(src,'scripts/covariate_utils.R'))
options(survey.lonely.psu='adjust',warn=1);data.table::setDTthreads(2);set.seed(20261005)
dir.create('private_derived',showWarnings=FALSE,mode='0700');dir.create('results',showWarnings=FALSE)
out<-paste0('results/stage',stage);dir.create(out,showWarnings=FALSE)
if(file.exists(file.path(out,'COMPLETE')))stop('Completed stage is immutable')
raw<-'@XPT_ROOT@'
paths<-c(file.path(src,'data_derived/stage6_covariates_mi/mec_stage6_encoded_frame.rds'),file.path(src,'data_derived/stage4_exposure/fpca_scores.csv'),file.path(src,'data_derived/stage7_primary_models/primary_complete_case_models.rds'),file.path(src,'config/stage6_covariate_mi_contract_2026-08-27.yml'),file.path(src,'scripts/covariate_utils.R'),file.path(bench,'private_derived/person_mims_metrics.csv'),file.path(bench,'benchmark_utils.R'),unlist(lapply(c('G','H'),function(cy)file.path(raw,paste0(c('DXX','DXXAG','BMX'),'_',cy,'.XPT')))))
sha<-function(p)strsplit(system2('sha256sum',shQuote(p),stdout=TRUE),'[[:space:]]+')[[1]][1]
hash<-vapply(paths,sha,character(1));fwrite(data.table(path=paths,sha256=hash),file.path(out,'input_hashes.csv'))
f<-as.data.table(readRDS(paths[1]));p<-fread(file.path(bench,'private_derived/person_mims_metrics.csv'));sc<-fread(paths[2]);key<-function(d)paste(d$cycle,d$SEQN)
stopifnot(nrow(f)==19151,nrow(sc)==1830,nrow(p)==1830,!anyDuplicated(key(f)),!anyDuplicated(key(sc)),!anyDuplicated(key(p)),setequal(key(p),key(sc)),setequal(unique(as.character(f$cycle)),c('G','H')))
ix<-match(key(p),key(f));stopifnot(!anyNA(ix),setequal(ix,which(f$exposure_eligible)))
si<-match(key(sc),key(f));for(v in fpc_terms)stopifnot(max(abs(f[[v]][si]-sc[[v]]))<1e-12)
stopifnot(sha(paths[2])=='3d277a686b57407f9c0eef5911efc06a4875a4841413929daf9ec2ff36140524')
norm<-list();for(v in c('daily_mims','peak60_mims','daily_std1440')){z<-weighted_standardize(p[[v]],f$WTMEC4YR[ix]);p[,(paste0(v,'_z')):=z$z];norm[[v]]<-data.table(metric=v,mean=z$mean,sd=z$sd)}
for(v in setdiff(names(p),c('cycle','SEQN'))){f[,(v):=NA_real_];set(f,ix,v,p[[v]])}
fwrite(rbindlist(norm),file.path(out,'exposure_standardization.csv'))
frozen_fields<-data.table::copy(names(f));join_audit<-list()
for(cy in c('G','H'))for(nm in c('DXX','DXXAG','BMX')){
 d<-as.data.table(haven::read_xpt(file.path(raw,paste0(nm,'_',cy,'.XPT'))));stopifnot(!anyDuplicated(d$SEQN));fi<-which(f$cycle==cy);stopifnot(length(fi)>0);di<-match(f$SEQN[fi],d$SEQN)
 # Raw unique fields only: preserve the original frozen covariate and percentage fields.
 # The exclusion list is fixed before either cycle is read. A field created for
 # G must still be populated for H; never clear the G values on the second pass.
 for(v in setdiff(names(d),frozen_fields)){
  if(!v%in%names(f))f[,(v):=NA_real_]
  values<-as.numeric(d[[v]][di]);set(f,fi,v,values)
  stopifnot(identical(as.numeric(f[[v]][fi]),values))
  join_audit[[paste(cy,nm,v)]]<-data.table(cycle=cy,component=nm,field=v,frame_n=length(fi),source_n=nrow(d),matched_keys=sum(!is.na(di)),nonmissing_matched_values=sum(!is.na(values)),assignment_identical=TRUE)
 }
}
raw_join_audit<-rbindlist(join_audit)
fwrite(raw_join_audit,file.path(out,'raw_join_audit.csv'))
# Test coverage of new columns in both cycles, not merely assignments which
# happened to run. A names(f) alias can silently grow when data.table adds columns.
required_new_fields<-list(DXX=c('DXDTOFAT','DXDLALE','DXDRALE','DXDLLLE','DXDRLLE'),DXXAG=c('DXXVFATM','DXXAGRAT'))
for(nm in names(required_new_fields))for(v in setdiff(required_new_fields[[nm]],frozen_fields)){
 coverage<-raw_join_audit[component==nm&field==v]
 stopifnot(nrow(coverage)==2L,setequal(coverage$cycle,c('G','H')),all(coverage$assignment_identical),all(coverage$nonmissing_matched_values>0L))
}
pos<-function(x)is.finite(x)&x>0
f[,height_m:=BMXHT/100];f[,fat_kg:=DXDTOFAT/1000];f[,alm_kg:=(DXDLALE+DXDRALE+DXDLLLE+DXDRLLE)/1000]
f[,fmi:=fat_kg/height_m^2];f[,almi:=alm_kg/height_m^2];f[,logvat:=log(ifelse(pos(DXXVFATM),DXXVFATM/1000,NA_real_))];f[,ag:=DXXAGRAT]
f[,logfat:=log(ifelse(pos(fat_kg),fat_kg,NA_real_))];f[,logalm:=log(ifelse(pos(alm_kg),alm_kg,NA_real_))];f[,logheight:=log(ifelse(pos(height_m),height_m,NA_real_))]
f[,ok_fmi:=domain_total_fat&pos(fat_kg)&pos(height_m)]
f[,ok_almi:=exposure_eligible&DXAEXSTS%in%c(1,2)&DXALATV%in%0&DXARATV%in%0&DXALLTV%in%0&DXARLTV%in%0&pos(DXDLALE)&pos(DXDRALE)&pos(DXDLLLE)&pos(DXDRLLE)&pos(alm_kg)&pos(height_m)]
f[,ok_logvat:=exposure_eligible&DXXAGST%in%c(1,2)&DXXVATV%in%0&pos(DXXVFATM)]
f[,ok_ag:=exposure_eligible&DXXAGST%in%c(1,2)&DXXANTV%in%0&DXXGYTV%in%0&pos(ag)]
ct<-yaml::read_yaml(paths[4]);kn<-unlist(ct$encoding$age$knots);bo<-unlist(ct$encoding$age$boundary_knots)
C<-sprintf('ns(age_years_exam,knots=c(%s),Boundary.knots=c(%s))*sex_f + race_f + INDFMPIR + household_education_f + season_f + cycle_f',paste(format(kn,digits=16),collapse=','),paste(format(bo,digits=16),collapse=','))
encode<-function(d){d<-as.data.frame(d);d$sex_f<-factor(d$sex_f,levels=c('Male','Female'));d$race_f<-normalize_ridreth3_factor(d$race_f,'extension');d$household_education_f<-relevel(factor(d$household_education_f,levels=c('Less than 9th grade','9th-11th grade','High school/GED','Some college/AA','College graduate or above')),'High school/GED');d$season_f<-factor(d$season_f,levels=c('Nov-Apr','May-Oct'));d$cycle_f<-factor(d$cycle_f,levels=c('2011-2012','2013-2014'));d}
make<-function(d)svydesign(ids=~SDMVPSU,strata=~SDMVSTRA,weights=~WTMEC4YR,nest=TRUE,data=encode(d))
full<-make(f);stopifnot(degf(full)==32)
old<-readRDS(paths[3]);rep<-list()
for(nm in c('total_fat','trunk_fat')){dd<-full[f[[paste0('domain_',nm,'_cc')]]%in%TRUE,];m<-svyglm(benchmark_formula(if(nm=='total_fat')'DXDTOPF'else'DXDTRPF',C,'M3'),dd);delta<-max(abs(coef(m)-coef(old[[nm]])),abs(vcov(m)-vcov(old[[nm]])));stopifnot(delta<1e-8);rep[[nm]]<-data.table(outcome=nm,max_difference=delta,status='PASS')}
fwrite(rbindlist(rep),file.path(out,'original_replication.csv'))
for(cy in c('G','H'))stopifnot(sum(f$cycle==cy&is.finite(f$DXDTOFAT))>0,sum(f$cycle==cy&is.finite(f$DXXVFATM))>0)
ys<-if(stage=='A')c('fmi','almi')else c('logvat','ag');co<-jo<-au<-vi<-list();mods<-list();counts<-list();psuout<-list()
fit<-function(y,mask,scenario,Cuse=C,volume='daily_mims_z',ids=paste0('M',0:4)){
 d<-full[mask%in%TRUE,];mm<-list();stopifnot(nrow(d$variables)>0)
 for(id in ids){m<-svyglm(benchmark_formula(y,Cuse,id,volume),d);g<-model_sample_guard(m,d,y);stopifnot(m$df.residual>0,qr(model.matrix(m))$rank==ncol(model.matrix(m)));dg<-diagnose_model(m,d);stopifnot(is.finite(dg$summary$condition),dg$summary$condition<1e10)
 tag<-paste(y,scenario,id);z<-coefficient_table(m);z[,`:=`(outcome=y,scenario=scenario,model=id,n=nrow(d$variables))];co[[tag]]<<-z;dg$summary[,`:=`(outcome=y,scenario=scenario,model=id)];au[[tag]]<<-dg$summary;dg$vif[,`:=`(outcome=y,scenario=scenario,model=id)];vi[[tag]]<<-dg$vif
if(id=='M4'){j<-as.data.table(wald_block(m,fpc_terms));j[,`:=`(outcome=y,scenario=scenario,comparison='fpc_given_conventional',n=nrow(d$variables))];jo[[tag]]<<-j};mm[[id]]<-m
 }
 mods[[paste(y,scenario)]]<<-mm;invisible(mm)
}
for(y in ys){valid<-f[[paste0('ok_',y)]]%in%TRUE;cc<-valid&f$main_covariates_complete_encoded%in%TRUE;counts[[y]]<-data.table(outcome=y,exposure_n=1830,valid_n=sum(valid),complete_case_n=sum(cc),excluded_covariates=sum(valid&!cc),zero_vat_exposure=sum(f$exposure_eligible&f$DXXVFATM%in%0))
 fit(y,cc,'primary');fit(y,cc,'wear_normalized',volume='daily_std1440_z',ids=c('M2','M4'))
 fit(y,cc&rowSums(abs(as.matrix(f[,..fpc_terms]))>4,na.rm=TRUE)==0,'exclude_extreme_fpc',ids=c('M2','M4'))
 if(stage=='A'){fit(y,cc&f$ok_fmi%in%TRUE&f$ok_almi%in%TRUE,'composition_common_sample',ids=c('M2','M4'));fit(if(y=='fmi')'logfat'else'logalm',cc,'allometric',paste(C,'+ logheight'),ids=c('M2','M4'))}
 if(stage=='B'){cm<-cc&f$ok_fmi%in%TRUE;fit(y,cm,'regional_common_unconditioned',ids=c('M2','M4'));fit(y,cm,'total_fat_conditioned',paste(C,'+ logfat + logheight'),ids=c('M2','M4'))}
 # Delete-one-PSU estimates diagnose influential clusters, not an alternative primary variance estimator.
 dv<-full$variables;clusters<-unique(paste(dv$SDMVSTRA[cc],dv$SDMVPSU[cc]));for(cl in clusters){mask<-cc&paste(dv$SDMVSTRA,dv$SDMVPSU)!=cl;ds<-full[mask,];m<-svyglm(benchmark_formula(y,C,'M2'),ds);mg<-model_sample_guard(m,ds,y);stopifnot(m$df.residual>0,qr(model.matrix(m))$rank==ncol(model.matrix(m)),all(is.finite(coef(m))),all(is.finite(vcov(m))));z<-coefficient_table(m)[term%in%c('daily_mims_z','peak60_mims_z')];z[,`:=`(outcome=y,excluded_cluster=cl,n=mg$n_actual,design_df=degf(ds),sample_guard_pass=TRUE)];psuout[[paste(y,cl)]]<-z}
}
fwrite(rbindlist(counts),file.path(out,'availability.csv'));fwrite(rbindlist(co,fill=TRUE),file.path(out,'coefficients.csv'));fwrite(rbindlist(jo,fill=TRUE),file.path(out,'joint_tests.csv'));fwrite(rbindlist(au,fill=TRUE),file.path(out,'model_audit.csv'));fwrite(rbindlist(vi,fill=TRUE),file.path(out,'vif.csv'));fwrite(rbindlist(psuout),file.path(out,'delete_psu_diagnostic.csv'))
saveRDS(list(f=f,full=full,C=C,models=mods),paste0('private_derived/stage',stage,'.rds'))
stopifnot(identical(hash,vapply(paths,sha,character(1))));capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'));writeLines('PASS: replication, hashes, model sample, rank, df',file.path(out,'COMPLETE'))
