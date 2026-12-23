.libPaths(c('@STAGE_ROOT@/mims_fmi_quantile_20261007/r_library',.libPaths()))
source('test_quantile_synthetic.R')
for(p in c('qr_functions.R','analysis.R'))parse(file=p)
cat('ALL_SYNTHETIC_TESTS_AND_PARSE_PASS\n')
