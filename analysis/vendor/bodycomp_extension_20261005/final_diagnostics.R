source('@STAGE_ROOT@/fpc_mims_benchmark_20260929/benchmark_utils.R');source('chain_diagnostics.R')
for(y in c('fmi','almi','logvat','ag')){imp<-readRDS(paste0('private_derived/mi_',y,'.rds'));fwrite(chain_diagnostics(imp),paste0('results/mi_chain_diagnostics_',y,'.csv'))}
# AG models and imputations completed before a missing optional rstan dependency
# stopped convergence export; recover diagnostics from those immutable cached imputations.
for(y in c('logvat','ag')){p<-paste0('private_derived/mi_corrected_condition_',y,'.rds');if(file.exists(p)){imp<-readRDS(p);fwrite(chain_diagnostics(imp),paste0('results/corrected_condition_MI_convergence_',y,'.csv'));if(!is.null(imp$loggedEvents))fwrite(as.data.table(imp$loggedEvents),paste0('results/corrected_condition_MI_events_',y,'.csv'));if(file.exists(paste0('results/corrected_condition_MI_coefficients_',y,'.csv')))writeLines('Models passed; cached chain diagnostic recovered',paste0('results/corrected_condition_MI_',y,'_COMPLETE'))}}
