#!/bin/bash
# Additional analyses; run after 06_figures_tables (ADD_03 completes table A and the Prism workbooks).
set -euo pipefail
cd "$(dirname "$0")"; PY=${FAP_PYTHON:-python}; T=../tests
$PY ADD_01_four_groups.py; Rscript $T/ADD_R01_four_groups.R
$PY ADD_02_mac_cd45_gate_sensitivity.py
$PY ADD_03_age.py; Rscript $T/ADD_R03_age.R
$PY ADD_04_cd45ra_state.py; Rscript $T/ADD_R04_cd45ra_state.R
$PY ADD_05_gate_composition.py; Rscript $T/ADD_R05_gate_composition.R
$PY ADD_06_mac_dead_fraction.py; Rscript $T/ADD_R06_mac_dead_fraction.R
$PY ADD_07_exhaustion_heatmap.py
$PY ADD_08_t_lineages_pct_t.py; Rscript $T/ADD_R08_t_lineages_pct_t.R
$PY ADD_09_follicle_criterion.py
$PY ADD_12_mac_without_follicle_suspect.py; Rscript $T/ADD_R12_mac_without_follicle_suspect.R
$PY ADD_13_run_balance.py; Rscript $T/ADD_R13_run_balance.R
# ADD_10_gating_example.py (NK/T) and ADD_14_mac_gating_example.py (MAC) need the code of one sample and are started by hand
