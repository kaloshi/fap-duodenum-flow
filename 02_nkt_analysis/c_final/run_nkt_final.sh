#!/bin/bash
# NK/T final analysis: readouts per sample, adenoma vs normal, Spigelman with denominator L3, figures; then the R checks.
set -euo pipefail
cd "$(dirname "$0")"; PY=${FAP_PYTHON:-python}; T=../../tests
for s in NF_01_readouts_ad0_ad1 NF_02_spigelman_L3 NF_02b_nkmarker_spigelman_L3 NF_05_ar_er_sex NF_03_figures NF_06_b_like_cd4 NF_07_ranked_results; do $PY $s.py; done
for s in NF_R01_check NF_R06_check NF_R07_check_prism; do Rscript $T/$s.R; done
