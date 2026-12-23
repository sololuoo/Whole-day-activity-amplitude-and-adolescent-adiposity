.libPaths(c('@STAGE_ROOT@/mims_fmi_quantile_20261007/r_library',.libPaths()))
source('test_MI_pooling_synthetic.R');invisible(parse(file='mi_analysis.R'))
cat('MI_SYNTHETIC_AND_PARSE_PASS\n')
