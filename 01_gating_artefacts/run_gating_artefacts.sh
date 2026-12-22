#!/bin/bash
# NK/T: read the manual gates from the FlowJo workspaces (FlowKit, R check with CytoML) and determine artefact clusters.
# Usage: bash run_gating_artefacts.sh <workspace.wsp> [<workspace.wsp> ...]   (workspaces checked by hand, see docs/PIPELINE.md)
set -euo pipefail
cd "$(dirname "$0")"; PY=${FAP_PYTHON:-python}; T=../tests
$PY GS_01_read_gates.py "$@"            # gate membership per event and counts
Rscript $T/GS_R01_gates_cytoml.R "$@"     # independent reading with CytoML
$PY CL_01_artefact_clusters.py             # k-means over all runs, artefact rule per cluster
Rscript $T/CL_R01_check.R
$PY CL_03_exclusion_plot.py              # control images of the excluded clusters
