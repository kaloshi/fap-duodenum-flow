#!/bin/bash
# NK/T: B-like cells per sample (denominator L3) and follicle flag. NB_02 needs the clinical table of SP_01 (run 03_nkt_spigelman first).
set -euo pipefail
cd "$(dirname "$0")"; PY=${FAP_PYTHON:-python}; T=../../tests
$PY NB_01_b_cells_per_sample.py; $PY NB_02_follicle_spigelman.py
Rscript $T/NB_R01_check.R; Rscript $T/NB_R02_question2.R
