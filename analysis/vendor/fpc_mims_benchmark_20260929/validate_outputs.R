source('benchmark_utils.R');cfg<-jsonlite::fromJSON('config.json')
models<-readRDS('private_derived/benchmark_model_objects.rds');jj<-fread('results/joint_tests.csv');au<-fread('diagnostics/model_common_sample_guard.csv');mi<-fread('diagnostics/mi_actual_sample_design_audit.csv')
stopifnot(nrow(au)==20,all(au$key_identical),all(au$model_rows_identical),all(au$outcome_values_identical),nrow(mi)==240,all(mi$key_identical),all(mi$residual_df>0))
for(nm in c('total_fat','trunk_fat')) {
 orig<-readRDS(file.path(cfg$source_root,'data_derived/stage7_primary_models/primary_complete_case_models.rds'))[[nm]]
 ours<-models[[paste('complete_case',nm)]]$M3
 stopifnot(max(abs(coef(ours)-coef(orig)))<1e-8,ours$df.residual==orig$df.residual)
 m4<-models[[paste('complete_case',nm)]]$M4
 ref<-survey::regTermTest(m4,~fpc_svy_z1+fpc_svy_z2+fpc_svy_z3+fpc_svy_z4,method='Wald')
 x<-jj[scenario=='complete_case'&outcome==nm&comparison=='fpc_given_conventional']
 if(x$status=='ESTIMABLE')stopifnot(abs(x$statistic-as.numeric(ref$Ftest))<1e-8,abs(x$p_raw-ref$p)<1e-8)
 stopifnot(au[outcome==nm&scenario=='complete_case',all(n_actual==cfg$expected_cc_n[[nm]])])
 for(mid in c('M0','M1','M2','M3','M4'))stopifnot(nrow(model.frame(models[[paste('complete_case',nm)]][[mid]]))==cfg$expected_cc_n[[nm]])
}
primary<-jj[scenario=='complete_case'&comparison=='fpc_given_conventional'][order(p_raw)]
if(all(primary$status=='ESTIMABLE')){want<-pmin(1,c(2*primary$p_raw[1],max(2*primary$p_raw[1],primary$p_raw[2])));stopifnot(max(abs(primary$p_holm_main-want))<1e-12)}
figs<-list.files('results/diagnostic_figures',pattern='[.](pdf|png)$',full.names=TRUE);stopifnot(length(figs)==8,all(file.info(figs)$size>1000))
status<-jsonlite::fromJSON('results/ANALYSIS_COMPLETE.json');stopifnot(status$input_hashes_unchanged,status$environment=='hum_Database')
jsonlite::write_json(list(status='PASS',model_sample_rows=nrow(au),imputation_audit_rows=nrow(mi),original_models_replicated=TRUE,main_tests_independently_checked_with_regTermTest=TRUE,figure_files=length(figs)), 'results/OUTPUT_VALIDATION.json',auto_unbox=TRUE,pretty=TRUE)
cat('INDEPENDENT_OUTPUT_VALIDATION_PASS\n')
