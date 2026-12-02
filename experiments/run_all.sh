#!/bin/bash
# Regenerate every output in data/outputs (about 10 minutes on 8 cores), then the figures.
set -e
cd "$(dirname "$0")"
python3 run_configurations.py
python3 run_c4mip.py
python3 run_ssp.py
python3 run_zec.py
python3 run_shapley.py
python3 shapley_interactions.py
python3 run_discounting.py
python3 run_standard_settings.py      # horizon check + gradual-only
python3 run_pulse_joos.py
python3 run_permafrost_magnitude.py
python3 run_shapley_discounting.py   # needs standard_settings_scc.csv
# re-optimisation (Paper 3) is solved on the VM; then: python3 analyze_reoptimization.py <folder>
cd ../figures && Rscript make_figures.R
