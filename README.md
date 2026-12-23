# Activity volume, peak intensity and concentration in relation to body composition among US adolescents

[**Version 1.0.0**](https://github.com/sololuoo/Whole-day-activity-amplitude-and-adolescent-adiposity/releases/tag/v1.0.0) · NHANES 2011–2014 · Cross-sectional study

This repository contains the analysis scripts, aggregate results and figure and table generators for the study. It compares three summaries of wrist accelerometry among adolescents aged 12–19 years.

| Measure | Definition |
| --- | --- |
| Daily MIMS | Daily movement volume in Monitor-Independent Movement Summary units, averaged across valid days |
| Peak-60 | Mean minute-level MIMS across the 60 most active minutes of a day |
| SHARE30 | Fraction of waking movement accumulated during the 30 most active waking minutes |

The three measures were compared in the same participants within each outcome. The complete-case samples comprised 1,483 adolescents for total-body fat percentage, 1,517 for trunk fat percentage, 1,481 for fat mass index (FMI) and 1,488 for appendicular lean mass index. The separate conditional FMI quantile analysis used 1,494 complete cases and its own standardization for Daily MIMS and Peak-60. These cross-sectional comparisons cannot establish a causal effect or an exercise prescription.

## Rebuild the tables and figures

Download the [versioned source archive](https://github.com/sololuoo/Whole-day-activity-amplitude-and-adolescent-adiposity/archive/refs/tags/v1.0.0.zip), extract it and open a terminal in the directory containing `run.py`. This route uses the included aggregate data. It does not download participant records or refit participant-level models.

Use Python 3.11 or later, R 4.4.x with `Rscript` on your path, and the R package `jsonlite`. Use a fresh output directory. In a shell with Python and R available, run the following commands.

Use C collation for the same ordering as the reference data. On Linux or macOS, run `export LC_COLLATE=C` before rendering. On Windows PowerShell, set `$env:LC_ALL='C'` and ensure that `R_LIBS_USER` points to your R package library if the library depends on the locale. The R graphics code sets a UTF-8 character locale on Windows.

```sh
python verify_release.py
python -m pip install -r requirements-render.txt
Rscript -e "if (!requireNamespace('jsonlite', quietly=TRUE)) install.packages('jsonlite', repos='https://cloud.r-project.org')"
python run.py render --out publication
```

| Where to look under `publication/` | Contents |
| --- | --- |
| `main_tables/` | Tables 1 and 2 as CSV, table notes and figure legends in Markdown |
| `upload/Figure_1.pdf` through `Figure_3.pdf` | Study samples, association and prediction comparisons, and conditional FMI quantiles |
| `upload/Additional_file_1.pdf` | Supplementary methods and Figures S1–S9 |
| `upload/Additional_file_2.xlsx` | Index, supplementary Tables S1–S13, notes and source map |
| `aggregate_checked/published_comparison.json` | Comparison of 966 result records and 13,524 fields with the reference results |

The workflow reconstructs the sample counts, recomputes Benjamini–Hochberg and Holm adjustments, validates the results and renders the figures. The 966 records span 135 test families. They include sensitivity analyses and are not independent discoveries. See Table S12 for the adjustment scopes. The `Source_Map` worksheet uses paths relative to [aggregate/](aggregate/).

## Refit models from public data

The full workflow was developed on Linux with Python 3.12.13, R 4.4.3, Git and standard Unix tools. It needs additional statistical libraries and enough space for the minute-level accelerometer files, imputations and intermediate results. Consult [environment versions](analysis/runtime_versions.json), the [R dependency record](analysis/vendor/core/renv.lock) and the [workflow guide](analysis/README.md) before starting. The rendering requirements alone do not install the statistical environment.

1. Review the [26 public input files](data/public_inputs.csv). Download the original releases to a local directory, or omit `--download` to verify existing files.
2. Copy the example configuration. Enter absolute paths for `raw_root`, a new and separate `run_root`, `python` and `Rscript`. Keep newly generated participant-level files outside this repository.
3. Inspect the plan and run the analysis. The resampling and imputation stages may take substantial time.

```sh
python data/fetch_inputs.py /data/nhanes_xpt --download
cp analysis/config.example.json study_config.json
# Edit study_config.json before running the next two commands.
python analysis/run_analysis.py from-raw --config study_config.json --plan
python run.py from-raw --config study_config.json --out publication_from_raw
```

To reuse your own complete checkpoints, specify the selected branches and local paths as described in the [workflow guide](analysis/README.md). Run `python run.py resume-frozen --config checkpoint_config.json --out publication_from_checkpoints`. The checkpoint files are not distributed. Use `--resume` to continue completed stages within the same working directory.

## Check reproducibility

```sh
python -m unittest discover -s analysis/vendor/core/tests
python analysis/test_portable_interfaces.py
python -m unittest discover -s tests
python analysis/validate_aggregate_numeric.py --reference aggregate --candidate publication/aggregate_checked --out publication/aggregate_comparison.json
```

The [reproduction record](validation/reproduction_record.md) distinguishes earlier model refits, reused checkpoints and checks of aggregate outputs. The [release inventory](MANIFEST.json) gives the SHA-256 value of each distributed file except the inventory itself. Historical manifests document earlier versions. Paths in those records may include earlier working names.

## Sources and reuse

The National Center for Health Statistics makes the [NHANES public-use data](https://wwwn.cdc.gov/nchs/nhanes/) available. No participant-level records are distributed here. See [source credits](SOURCES.md) for the CDC reference materials and [LICENSE](LICENSE) for the project software.

To cite this implementation, include the study title, [release v1.0.0](https://github.com/sololuoo/Whole-day-activity-amplitude-and-adolescent-adiposity/releases/tag/v1.0.0) and the Git commit shown on the release page.
