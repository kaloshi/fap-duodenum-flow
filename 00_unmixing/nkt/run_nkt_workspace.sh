#!/bin/bash
# NK/T panel: FlowJo workspace with automatic pre-gating (cells -> singlets -> CD45+ leukocytes -> live -> lymphocytes) on the
# gating version G2P2_187_DT of all runs (AV_81); check of the gate counts with FlowKit (AV_82) and CytoML (AV_83).
# The gates are then checked and adjusted by hand in FlowJo (manual step, docs/PIPELINE.md).
# Usage: bash run_nkt_workspace.sh <output.wsp> <run> [<run> ...]
set -euo pipefail
W=${1:?Usage: run_nkt_workspace.sh <output.wsp> <run> ...}; shift
cd "$(dirname "$0")"; PY=${FAP_PYTHON:-python}; : "${FAP_DATA_ROOT:?}"
ARGS=()
for r in "$@"; do ARGS+=("Run $r=$FAP_DATA_ROOT/NK_Run_${r}_entmischt/FlowJo_G2P2_187_DT"); done
$PY -W ignore AV_81_build_wsp.py "$W" "${ARGS[@]}" | tail -1
$PY -W ignore AV_82_check_wsp.py "$W" | tail -n 3
Rscript AV_83_check_wsp.R "$W" 2>&1 | tail -n 3
