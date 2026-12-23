# Computational workflow

Run commands from the root of the unpacked code archive. The default interface is `run.py`. For an inspectable statistical-stage plan, use `python analysis/run_analysis.py from-raw --config study_config.json --plan`.

## Inputs and working directories

`raw_root` points to the original NHANES public-use XPT directory. `run_root` is a new analysis directory. `python` and `Rscript` identify executables in the selected environment. `extra_r_library` can name an additional installed R library. Set `threads` to the number of threads allocated to the job. Separate input paths and output paths must be used.

The `vendor/` subdirectories contain analysis code and scientific contracts. Their path tokens are resolved into executable and data paths in a private working copy when the pipeline runs. Invoke the wrapper before running individual working scripts. The survey weights, strata, clusters, analysis domains, candidate registry, knots, imputation methods, random seeds and adjustment families are defined by the study scripts and contracts.

## Stage order

1. The core branch verifies the 24 core raw-file hashes, builds the survey frame, processes both cycles of minute data and derives the activity profiles. It fits the fPC and GMM models and the subsequent sensitivity, secondary-outcome and stability analyses. The two regional raw DXA files are checked separately.
2. The benchmark branch derives Daily MIMS and Peak-60 and compares conventional and fPC models. The body-composition branch fits the FMI, ALMI and regional models, including nonlinear total-fat adjustment and compatible multiple imputation.
3. The activity-shape branch computes the low-dimensional intensity measures and fits the RCS and imputation analyses. The conditional FMI quantile branch implements the 999-replicate primary analysis and 399-replicate imputation sensitivity analysis. The latter uses the corrected covariance scale, 1/(399−1).
4. The SHARE30 branch derives day-level shares from valid waking minutes and constructs the person-level exposure. The bridge branch fits the common-sample models, performs multiple imputation and repeated fivefold cross-validation, and derives the conditional and cycle-specific comparisons.
5. The historical candidate workflow in `history/rebuild_history.py` recreates the Stage 6 candidate measures, Stage 7 tests and P0/P1/P2 follow-up used in Table S13. The survey-frame descriptive table, aggregate export, multiplicity recalculation and publication rendering follow the model stages.

## Modes and checks

`from-raw` does not substitute a frozen computational branch. The raw and regional reference files are checked against historical byte-level hashes. Newly generated intermediate files can have different serialization across environments. The pipeline records these new hashes separately and checks sample keys, data definitions and model results.

`resume-frozen` accepts the branch keys `core`, `benchmark`, `body`, `shape`, `quantile`, `share` and `bridge`. For each key in `reuse_branches`, specify a corresponding branch directory in `frozen_roots`. For `share`, a model-frame file is also accepted. To reuse historical inputs, the optional `history.feature_checkpoint` points to the four files in the Stage 6 directory and `history.candidate_ledger` points to the registered Stage 7 ledger. The ledger hash and all 168 candidate–outcome records are validated before reuse. If these fields are omitted, the historical workflow rebuilds the inputs.

The wrapper records completed stages and checkpoint reuse in `stage_status.json`. The aggregate exporter checks paths against the release allowlist. During rendering the family registry and adjusted P values are rebuilt, and independent R and Python checks validate the published results. The repository contains additional scientific diagnostics; the stage plan specifies which are executed by the normal entry point.

```bash
python analysis/test_portable_interfaces.py
python analysis/run_core_compute.py --core analysis/vendor/core --plan
python analysis/validate_aggregate_numeric.py --reference aggregate --candidate /path/to/rebuilt/aggregate_checked --out comparison.json
```

The final command compares numeric values, missingness, data labels and row order across approved aggregate CSVs. Its numerical tolerance is for replication of an existing calculation.

