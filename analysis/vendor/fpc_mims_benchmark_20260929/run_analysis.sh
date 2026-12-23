#!/usr/bin/env bash
set -euo pipefail
umask 077
python -m unittest test_metrics
Rscript test_models.R
python metrics.py config.json
Rscript analyze.R config.json
Rscript diagnostic_plots.R
conda list --explicit > results/conda_explicit.txt
sha256sum config.json metrics.py benchmark_utils.R analyze.R test_metrics.py test_models.R run_analysis.sh diagnostic_plots.R > results/code_hashes.sha256
