# Recalculate multiplicity only: no fitting, no replacement of frozen results.
Sys.setlocale('LC_CTYPE','English_United States.utf8')
root<-getwd();here<-file.path(root,'multiplicity_review_20261104')
stopifnot(dir.exists(here),dir.exists('daily_peak_share_bridge_20261104'))
ledger<-list();manifest<-list();counter<-0
read<-function(path)read.csv(path,stringsAsFactors=FALSE,check.names=FALSE,fileEncoding='UTF-8-BOM')
add<-function(path,branch,groups=character(),select=function(d)rep(TRUE,nrow(d)),pcol='p_raw',oldcol=NULL,oldmethod=NULL){
 d<-read(path);d$source_row<-seq_len(nrow(d));d<-d[select(d),,drop=FALSE];stopifnot(nrow(d)>0,all(is.finite(d[[pcol]])),all(d[[pcol]]>=0&d[[pcol]]<=1))
 fac<-if(length(groups))interaction(d[,groups,drop=FALSE],drop=TRUE,lex.order=TRUE)else factor(rep('all',nrow(d)))
 for(ix in split(seq_len(nrow(d)),fac)){
  z<-d[ix,,drop=FALSE];p<-z[[pcol]];fam<-paste(c(branch,if(length(groups))unlist(z[1,groups,drop=FALSE])else'all'),collapse=' :: ')
  labelcols<-intersect(c('outcome','term','terms','exposure','comparison','test','contrast','tau','model','id','candidate_id','metric','component','fpc','profile_a','label_a','profile_b','label_b'),names(z))
  label<-apply(z[,labelcols,drop=FALSE],1,function(x)paste(x,collapse=' | '))
  out<-data.frame(family=fam,branch=branch,source=path,source_row=z$source_row,label=label,m=length(p),p_raw=if('raw_p'%in%names(z))z$raw_p else p,p_for_adjustment=p,input_column=pcol)
  for(met in c('holm','BH','BY','bonferroni','hochberg','hommel'))out[[paste0('p_',met)]]<-p.adjust(p,met)
  out$original_adjustment<-if(is.null(oldcol))NA_real_ else z[[oldcol]]
  out$original_method<-if(is.null(oldmethod))''else oldmethod
  if(!is.null(oldcol))stopifnot(all(is.finite(z[[oldcol]])),max(abs(out[[paste0('p_',oldmethod)]]-z[[oldcol]]))<1e-10)
  counter<<-counter+1;ledger[[counter]]<<-out
  manifest[[counter]]<<-data.frame(family=fam,source=path,m=length(p),original_method=if(is.null(oldmethod))''else oldmethod,raw_below_005=sum(p<.05),holm_below_005=sum(out$p_holm<.05),BH_below_005=sum(out$p_BH<.05),BY_below_005=sum(out$p_BY<.05))
 }
}
b<-'daily_peak_share_bridge_20261104/results/'
add(paste0(b,'increment_tests.csv'),'bridge_conditional',groups='scenario',oldcol='p_holm12',oldmethod='holm')
add(paste0(b,'MI_coefficients.csv'),'bridge_MI_conditional',select=function(d)d$model=='DPS'&d$term%in%c('D','P','S'),oldcol='p_holm12',oldmethod='holm')
add(paste0(b,'share_RCS_tests.csv'),'bridge_SHARE_RCS',groups='test',oldcol='p_holm4',oldmethod='holm')
add(paste0(b,'share_cycle_interactions.csv'),'bridge_SHARE_cycle',oldcol='p_holm4',oldmethod='holm')
q<-'mims_fmi_quantile_20261007/results/'
add(paste0(q,'quantile_coefficients.csv'),'FMI_quantile_slopes',groups='scenario',oldcol='p_holm6',oldmethod='holm')
add(paste0(q,'quantile_heterogeneity.csv'),'FMI_quantile_Q75_Q25',groups='scenario',oldcol='p_holm2',oldmethod='holm')
add(paste0(q,'MI_scale_corrected/MI_quantile_coefficients.csv'),'FMI_quantile_MI_slopes',oldcol='p_holm6',oldmethod='holm')
add(paste0(q,'MI_scale_corrected/MI_quantile_heterogeneity.csv'),'FMI_quantile_MI_Q75_Q25',oldcol='p_holm2',oldmethod='holm')
s<-'mims_shape_rcs_20261007/results/'
add(paste0(s,'shape_joint_tests.csv'),'Lshape_joint_primary',select=function(d)d$scenario=='primary',oldcol='p_holm2',oldmethod='holm')
add(paste0(s,'shape_MI_joint_tests.csv'),'Lshape_joint_MI',oldcol='p_holm2',oldmethod='holm')
add(paste0(s,'RCS_tests.csv'),'Daily_Peak_RCS_new4',select=function(d)!is.na(d$p_bh_new4),oldcol='p_bh_new4',oldmethod='BH')
f<-'fpc_mims_benchmark_20260929/delivery_final/results/joint_tests.csv'
add(f,'fPC_given_conventional',groups='scenario',select=function(d)d$comparison=='fpc_given_conventional',oldcol='p_holm_main',oldmethod='holm')
add(f,'fPC_benchmark_exploratory',groups='scenario',select=function(d)d$comparison!='fpc_given_conventional',oldcol='p_bh_exploratory',oldmethod='BH')
p<-'question_led_successor_v1/P2/tests_all_families.csv'
add(p,'P2_SHARE_original',groups='family',pcol='p',oldcol='q',oldmethod='BH')
k<-'bodycomp_extension_20261005/results/key_conventional_effects_adjusted.csv'
for(col in c('p_bh8','p_bh4','p_bh12'))add(k,paste0('bodycomp_',col),select=function(d)!is.na(d[[col]]),oldcol=col,oldmethod='BH')
add(paste0(s,'RCS_nonlinearity_combined12.csv'),'Daily_Peak_RCS_cumulative12',oldcol='p_bh12',oldmethod='BH')
add('question_led_successor_v1/P2/historical_84pair_multiplicity_ledger.csv','historical_candidate84',groups='family',pcol='bh_input_p',oldcol='bh_q',oldmethod='BH')
r<-'RIDRETH3_full_rebuild_20260828/results/tables/'
add(paste0(r,'table2_primary_fpca_models.csv'),'original_fPC_primary',groups='analysis',oldcol='p_fdr_bh',oldmethod='BH')
add(paste0(r,'stage14_secondary_outcomes/secondary_fpc_models.csv'),'original_fPC_secondary_components',groups='analysis',oldcol='p_fdr_bh',oldmethod='BH')
add(paste0(r,'stage14_secondary_outcomes/secondary_fpc_joint_tests.csv'),'original_fPC_secondary_joint',groups='analysis',oldcol='p_fdr_bh',oldmethod='BH')
add(paste0(r,'stage14_secondary_outcomes/secondary_nonlinearity_tests.csv'),'original_fPC_secondary_nonlinearity',oldcol='p_fdr_bh',oldmethod='BH')
add('RIDRETH3_full_rebuild_20260828/evidence/results/stage13_weekday_weekend_metrics/fpc_traditional_metric_survey_associations.csv','original_fPC_traditional_metrics',oldcol='p_fdr_bh',oldmethod='BH')
for(file in c('sensitivity_accelerometer_fpca_joint_tests.csv','sensitivity_accelerometer_transform_smoothing_joint_tests.csv'))add(paste0(r,file),paste0('original_',sub('.csv','',file,fixed=TRUE)),groups='scenario',oldcol='p_holm',oldmethod='holm')
for(file in c('sensitivity_covariate_encoding_joint_tests.csv','sensitivity_cycle_joint_tests.csv','sensitivity_influence_age_fpca_joint_tests.csv','sensitivity_logit_fpca_joint_tests.csv','sensitivity_selection_weighted_fpca_joint_tests.csv','sex_interaction_joint_tests.csv','table2_primary_fpca_joint_tests.csv','tableS_gmm_dxa_global_tests.csv'))add(paste0(r,file),paste0('original_',sub('.csv','',file,fixed=TRUE)),groups='analysis',oldcol='p_holm',oldmethod='holm')
add(paste0(r,'sensitivity_fpca_flexible_joint_tests.csv'),'original_fPC_flexible_joint',groups='nonlinear_fpc',oldcol='p_holm_within_target',oldmethod='holm')
add(paste0(r,'tableS_gmm_dxa_pairwise_differences.csv'),'original_GMM_pairwise',groups=c('analysis','outcome'),oldcol='p_holm',oldmethod='holm')
add(paste0(r,'stage14_secondary_outcomes/secondary_interaction_joint_tests.csv'),'original_secondary_interaction',groups='group',oldcol='p_fdr_bh',oldmethod='BH')
k2<-'bodycomp_extension_20261005/results/key_fpc_increment_adjusted.csv'
for(col in c('p_holm4','p_holm2','p_holm6'))add(k2,paste0('bodycomp_fPC_',col),select=function(d)!is.na(d[[col]]),oldcol=col,oldmethod='holm')
all<-do.call(rbind,ledger);fam<-do.call(rbind,manifest)
write.csv(all,file.path(here,'ALL_DEFINED_FAMILIES_RECALCULATED.csv'),row.names=FALSE,fileEncoding='UTF-8')
write.csv(fam,file.path(here,'FAMILY_SUMMARY.csv'),row.names=FALSE,fileEncoding='UTF-8')
changed<-all[all$p_holm>=.05&all$p_BH<.05,]
write.csv(changed,file.path(here,'HOLM_TO_BH_CHANGED_ROWS.csv'),row.names=FALSE,fileEncoding='UTF-8')
capture.output(sessionInfo(),file=file.path(here,'R_sessionInfo.txt'))
cat('Rows:',nrow(all),'Families:',nrow(fam),'All original corrections reproduced.\n')
print(fam[grepl('bridge|FMI_quantile|Lshape',fam$family),c('family','m','holm_below_005','BH_below_005')],row.names=FALSE)
