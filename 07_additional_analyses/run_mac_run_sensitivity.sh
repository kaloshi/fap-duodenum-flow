#!/bin/bash
# MAC sensitivity analyses on the cell assignment:  bash run_mac_run_sensitivity.sh <reference_only | all_subsets>
#   reference_only: without the projected run (stage 1/2 = reference solution);  all_subsets: subsets also with the projected run (MP1_06 --subsets-with-projected-run).
# Repeats the MAC statistics in a separate work folder; stages not listed are read from the main analysis.
set -euo pipefail
MODE=${1:?reference_only | all_subsets}; cd "$(dirname "$0")/.."; PY=${FAP_PYTHON:-python}
st() { $PY -c "import sys; sys.path.insert(0, 'common'); import fapcfg; print(fapcfg.stage('$1'))"; }
for k in nkt_analysis nkt_final nkt_spigelman nkt_spigelman_input mac_projection mac_stage1_reference mac_stage2_reference; do export "FAP_STAGE_${k^^}=$(st $k)"; done
O=$(st additional)/mac_run_sensitivity/$MODE; mkdir -p "$O"
if [ "$MODE" = reference_only ]; then
  export FAP_STAGE_MAC_STAGE1=$FAP_STAGE_MAC_STAGE1_REFERENCE FAP_STAGE_MAC_STAGE2=$FAP_STAGE_MAC_STAGE2_REFERENCE FAP_MAC_WITHOUT_PROJECTED=1
else
  export FAP_STAGE_MAC_STAGE1=$O/stage1 FAP_STAGE_MAC_STAGE2=$O/stage2
  $PY 04_mac/h_projected_run/MP1_06_merge.py --subsets-with-projected-run; $PY 04_mac/e_stage2_subsets/MS_11_pc_cd45neg.py
fi
export FAP_STAGE_MAC_SPIGELMAN=$O/spigelman FAP_STAGE_MAC_ADENOMA=$O/adenoma_vs_normal FAP_STAGE_SPIGELMAN_GROUPS=$O/spigelman_groups FAP_STAGE_FIGURES=$O/figures FAP_STAGE_ADDITIONAL=$O/additional
$PY 04_mac/f_spigelman/MSP_01_spigelman_mac.py; Rscript tests/MSP_R01_check.R
$PY 04_mac/g_adenoma_vs_normal/MAN_01_adenom_normal.py; Rscript tests/MAN_R01_check.R
$PY 05_spigelman_groups/SG_01_groups_2x2.py; Rscript tests/SG_R01_check.R
$PY 07_additional_analyses/ADD_01_four_groups.py; Rscript tests/ADD_R01_four_groups.R
