#!/bin/bash
# NK/T panel: unmixing of one run; same chain for all runs:
#   1. V7_187_DT3  : AutoSpectral (joint, AF per cell) with V7 spectra, AF library learned with G2P2, deflation TCRgd/Lineage/c-kit       (AV_84)
#   2. V7MIX       : single channels replaced by cell-wise WLS without AF (config/nkt_channel_rules.yml)                                  (AV_87)
#   3. G2P2_187_DT : AutoSpectral with G2P2 spectra, deflation TCRgd (version used for gating)                                           (AV_84)
#   4. FINAL       : per marker the channel of G2P2_187_DT or V7MIX (config/nkt_channel_rules.yml)                                       (AV_92)
#   5. FINAL_K     : residual-spillover correction FINAL x (I+K)^-1 with config/nkt_residual_spillover_K.json                            (QN_03, check QN_R03)
#   For each version FlowJo copies (AV_75) and an independent check (AV_76). Then: run_nkt_workspace.sh.
# Usage: bash run_nkt_unmixing.sh <run number>      (environment: config/paths.example.env)
set -euo pipefail
r=${1:?usage: run_nkt_unmixing.sh <run>}
cd "$(dirname "$0")"; HIER=$(pwd); REPO=$(cd ../.. && pwd)
PY=${FAP_PYTHON:-python}; : "${FAP_DATA_ROOT:?}"; : "${FAP_REF_NKT_SPECTRA_DIR:?}"
SP="$FAP_REF_NKT_SPECTRA_DIR"; R="$FAP_DATA_ROOT/NK_Run_$r"; E="$FAP_DATA_ROOT/NK_Run_${r}_entmischt"
[ -d "$R" ] || { echo "missing: $R"; exit 2; }
mkdir -p "$E"
kopien() {  # $1 = Fassung
  Rscript AV_75_flowjo_copies.R "$E/FCS/$1" "$R" "$E/FlowJo_$1/gefaerbt" > /dev/null
  Rscript AV_75_flowjo_copies.R "$E/FCS_ungefaerbt_B/$1" "$R" "$E/FlowJo_$1/ungefaerbt_haelfteB" halbB > /dev/null
  $PY AV_76_check_flowjo_copies.py "$E/FCS/$1" "$R" "$E/FlowJo_$1/gefaerbt" | tail -1
  $PY AV_76_check_flowjo_copies.py "$E/FCS_ungefaerbt_B/$1" "$R" "$E/FlowJo_$1/ungefaerbt_haelfteB" | tail -1
}
echo "$(date +%H:%M) Start Run $r"
Rscript AV_84_unmix_run_defl.R "$SP/V7.csv" V7_187_DT3 "$R" "$E" TCRgd,Lineage,c-kit "$SP/G2P2.csv" > "$E/AV_84_V7_187_DT3.log" 2>&1
kopien V7_187_DT3
$PY -W ignore AV_87_mix_run.py "$R" "$E" | tail -1
kopien V7MIX
Rscript AV_84_unmix_run_defl.R "$SP/G2P2.csv" G2P2_187_DT "$R" "$E" TCRgd > "$E/AV_84_G2P2_187_DT.log" 2>&1
kopien G2P2_187_DT
$PY -W ignore AV_92_channel_choice_final.py fap "$E" | tail -1
kopien FINAL
for u in FCS FCS_ungefaerbt_B; do
  $PY -W ignore "$REPO/00_unmixing/qc_tool/QN_03_apply_K.py" "$REPO/config/nkt_residual_spillover_K.json" "$E/$u/FINAL" "$E/$u/FINAL_K"
done
Rscript "$REPO/tests/QN_R03_check_K.R" "$REPO/config/nkt_residual_spillover_K.json" "$E/FCS/FINAL" "$E/FCS_ungefaerbt_B/FINAL" 2>&1 | tail -2
kopien FINAL_K
echo "$(date +%H:%M) run $r done"
