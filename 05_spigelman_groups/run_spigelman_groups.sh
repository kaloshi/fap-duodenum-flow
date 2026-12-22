#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"; PY=${FAP_PYTHON:-python}
$PY SG_01_groups_2x2.py; Rscript ../tests/SG_R01_check.R
