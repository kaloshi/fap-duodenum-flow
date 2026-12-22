#!/bin/bash
# Original analysis from the raw FCS files, with the reproduction package (tools/reproduction_package.py, docs/REPRODUCE.md section 5):
#   bash reproduce_original.sh <package> <raw data folder> <new work folder> [section ...]
# Sections (default: all, in this order):
#   check       raw files and package complete and unchanged
#   nkt_raw     NK/T unmixing of all runs, from the raw files
#   nkt         NK/T gates, artefact clusters, clustering, populations
#   mac_raw     MAC unmixing of all runs, from the raw files, up to the events with the manual CD45 gate
#   mac         stored MAC clusters, merged with the projected run
#   statistics  all statistics, figures and tables, MAC sensitivity analyses
#   compare     all tables against the expected ones
# The raw data folder is only read: <work folder>/data contains links to it and receives the unmixed files; results are in <work folder>/analysis.
set -euo pipefail
[ $# -ge 3 ] || { sed -n 2,13p "$0"; exit 2; }
P=$(cd "$1" && pwd); RAW=$(cd "$2" && pwd); mkdir -p "$3"; W=$(cd "$3" && pwd); shift 3; cd "$(dirname "$0")"
export FAP_PYTHON=${FAP_PYTHON:-python} FAP_DATA_ROOT="$W/data" FAP_WORK_ROOT="$W/analysis"; . "$P/env.sh"; export RETICULATE_PYTHON=${RETICULATE_PYTHON:-$(command -v "$FAP_PYTHON")}
mkdir -p "$FAP_DATA_ROOT/FlowJo" "$FAP_WORK_ROOT"
for d in "$RAW"/NK_Run_[0-9] "$RAW"/MAC_Run_[0-9] "$RAW"/MAC_WLSM_Sony; do [ ! -d "$d" ] || [ -e "$FAP_DATA_ROOT/$(basename "$d")" ] || ln -s "$d" "$FAP_DATA_ROOT/"; done
T="$FAP_PYTHON tools/reproduction_package.py"; WSP=("$P"/inputs/workspaces/nkt/*.wsp)
runs() { $FAP_PYTHON -c "import sys; sys.path.insert(0, 'common'); import fapcfg; print(*fapcfg.runs('$1'))"; }
[ $# -gt 0 ] || set -- check nkt_raw nkt mac_raw mac statistics compare
for s in "$@"; do
  echo "=== $s ($(date +%H:%M))"
  case "$s" in
    check)      $T check "$P" "$RAW" ;;
    nkt_raw)    for r in $(runs nkt); do bash 00_unmixing/nkt/run_nkt_unmixing.sh "$r"; done ;;
    nkt)        mkdir -p "$FAP_WORK_ROOT/02a_nkt_analysis"; cp "$P"/stored/02a_nkt_analysis/* "$FAP_WORK_ROOT/02a_nkt_analysis/"   # stored UMAP coordinates, display only
                bash 01_gating_artefacts/run_gating_artefacts.sh "${WSP[@]}"; bash 02_nkt_analysis/a_clustering_populations/run_nkt_analysis.sh ;;
    mac_raw)    for x in autospectral gate2 cd45 unmixing apply_k; do bash 04_mac/run_mac.sh $x; done ;;
    mac)        for d in 04d_mac_stage1_reference 04e_mac_stage2_reference 04h_mac_projected_run; do mkdir -p "$FAP_WORK_ROOT/$d"; cp -r "$P/stored/$d/." "$FAP_WORK_ROOT/$d/"; done
                bash 04_mac/run_mac.sh merge ;;
    statistics) bash run_statistics.sh; for m in reference_only all_subsets; do bash 07_additional_analyses/run_mac_run_sensitivity.sh $m; done ;;
    compare)    $T compare "$P" "$FAP_WORK_ROOT" ;;
    *) echo "unknown section: $s"; exit 2 ;;
  esac
done
echo "=== done ($(date +%H:%M))"
