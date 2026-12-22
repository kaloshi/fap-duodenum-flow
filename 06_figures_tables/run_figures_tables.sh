#!/bin/bash
# Figures, Prism workbooks, tables A and B.
set -euo pipefail
cd "$(dirname "$0")"; PY=${FAP_PYTHON:-python}; T=../tests
for s in ES_01_figures_excel ES_02_annotation ES_06_supplement_neutral ES_03_tables HM_01_nkt_heatmaps_umap HM_02_mac_heatmap HM_03_nk_character_exhaustion; do $PY $s.py; done
Rscript $T/ES_R01_check.R; Rscript $T/ES_R03_check_tables.R
