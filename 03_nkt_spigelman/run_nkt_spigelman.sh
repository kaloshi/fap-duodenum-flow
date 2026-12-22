#!/bin/bash
# NK/T x Spigelman (exploratory). SP_00 writes the inputs without excluded patients.
set -euo pipefail
cd "$(dirname "$0")"; PY=${FAP_PYTHON:-python}; T=../tests
$PY SP_00_input_exclusions.py
$PY SP_01_spigelman_association.py; Rscript $T/SP_R01_check.R
$PY SP_09_nk_marker_trm.py; Rscript $T/SP_R09_check.R
$PY SP_11_expression_zscore.py; Rscript $T/SP_R11_check.R
$PY SP_14_decomposition_cd94.py; Rscript $T/SP_R14_check.R
