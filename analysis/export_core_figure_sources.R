# Data-only exports corresponding exactly to the source-data sections of core script 75.
args<-commandArgs(TRUE);root<-normalizePath(args[1]);library(data.table);library(yaml)
out_dir<-file.path(root,'results/manuscript_integration/figure12_v1');dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
effects<-fread(file.path(root,'data_derived/stage4_exposure/fpca_effect_curves.csv'));setnames(effects,'component','component_key')
variance<-fread(file.path(root,'results/qc/stage4/fpca_variance_direction.csv'));setnames(variance,c('component','cumulative'),c('component_key','cumulative_variance'))
semantic<-data.table(component_order=1:4,semantic_label=c('Overall amplitude','Earlier activity window','Earlier activity peak','Prolonged activity / reduced rest'))
effects<-merge(effects,variance[,.(component_key,component_order,variance_explained,cumulative_variance)],by='component_key',all.x=TRUE)
effects<-merge(effects,semantic,by='component_order',all.x=TRUE);effects[,component:=paste0('fPC',component_order)];setorder(effects,component,minute_of_day);stopifnot(!anyNA(effects))
fwrite(effects,file.path(out_dir,'figure1_panel_c_fpca_effects.csv'))
contract<-read_yaml(file.path(root,'config/figure12_submission_contract_v1.yml'))
b<-fread(file.path(root,'results/qc/stage5_gmm_stability_v2/gmm_psu_bootstrap_all_candidates_v2.csv'))
b<-b[candidate_key%in%c(contract$figure_2$selected_candidate,contract$figure_2$sensitivity_candidate)&success==TRUE]
b[,candidate_label:=factor(candidate_key,levels=c('3_VVE','4_VVE'),labels=c('G=3 VVE\nselected','G=4 VVE\nsensitivity; gate-ineligible'))]
fwrite(b,file.path(out_dir,'figure2_panel_c_bootstrap_ari.csv'))
cat('CORE_CURRENT_FIGURE_SOURCE_EXPORT_PASS\n')
