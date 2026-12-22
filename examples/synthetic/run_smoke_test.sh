#!/bin/bash
# Technical test of the pipeline with random data (make_synthetic_data.py): from the unmixed files with gate tables to statistics, figures and tables.
# Not covered: unmixing, FlowJo workspaces (GS_*, MB_*, MC_*, MH_*, MK_01, MP1_01/02, MK_R03/R04), residual-spillover page.  Results have no meaning.
# Usage: bash run_smoke_test.sh <empty output folder>      (FAP_PYTHON = Python interpreter, Rscript on the PATH)
set -uo pipefail
OUT=${1:?output folder}; HERE=$(cd "$(dirname "$0")" && pwd); REPO=$(cd "$HERE/../.." && pwd); PY=${FAP_PYTHON:-python}; export FAP_PYTHON=$PY PYTHONDONTWRITEBYTECODE=1
"$PY" "$HERE/make_synthetic_data.py" "$OUT" || exit 1
. "$OUT/env.sh"; mkdir -p "$OUT/logs"; cd "$REPO"; bad=0; n=0
run() {  # one script with log; a failing script does not stop the test but is reported; "ok" for tests/*.R means that all comparisons are within the tolerance
  local s=$1; shift; local l="$OUT/logs/$(basename "$s" | sed 's/\..*//')${1:+_$(basename -- "$1")}.log"; n=$((n + 1))
  case $s in *.py) "$PY" "$s" "$@" ;; *.sh) bash "$s" "$@" ;; *) Rscript "$s" "$@" ;; esac > "$l" 2>&1
  local rc=$?; if [ $rc -ne 0 ]; then bad=$((bad + 1)); echo "FAILED ($rc) $s $*  -> $l"; elif grep -q "CHECK FAILED" "$l"; then bad=$((bad + 1)); echo "CHECK FAILED $s -> $l"; else echo "ok      $s $*"; fi; }
A=02_nkt_analysis/a_clustering_populations; B=02_nkt_analysis/b_bcells_follicle; C=02_nkt_analysis/c_final; S=03_nkt_spigelman; M1=04_mac/d_stage1_clustering; M2=04_mac/e_stage2_subsets; MP=04_mac/h_projected_run
run 01_gating_artefacts/CL_01_artefact_clusters.py; run tests/CL_R01_check.R
for s in $A/AN_01_flowsom.py $A/AN_01b_foxp3_check.py tests/AN_R01b_foxp3.R $A/AN_02_flowsom_two_step.py $A/AN_03_metacluster_ward.py $A/AN_04_ad0_ad1.py $A/AN_05_gated_populations.py tests/AN_R05_check.R \
  $A/AN_08_sublineages_reference_style.py tests/AN_R08_check.R $A/AN_11_ilc_cd127.py tests/AN_R11_ilc_cd127.R $A/AN_12_cd3neg_subclusters.py $A/AN_14_abundance.py tests/AN_R14_abundance.R $A/AN_15_expression.py tests/AN_R15_expression.R \
  $A/AN_24_ie_trm_sex.py tests/AN_R24_ie_trm_sex.R; do run $s; done
"$PY" "$HERE/auto_decisions.py" start
for s in MK_02_cluster MK_03_classes_groups MK_04_suspected_artefacts; do run $M1/$s.py; done
run $M2/MS_00_input.py; run $M2/MS_02_leukocyte_clustering.R; run $M2/MS_04_profile_heatmap.py; "$PY" "$HERE/auto_decisions.py" metaclusters
run $M2/MS_05a_container_gmm.py; run $M2/MS_05_subcluster.R; run $M2/MS_06_labels_umap_heatmap.py; run tests/MS_R06_check_labels.R; "$PY" "$HERE/auto_decisions.py" fine
run $M2/MS_10_final_assignment.py; run tests/MS_R10_check.R; run 04_mac/run_mac.sh stage2_final   # the section again as a whole: adds MS_11 for the reference runs
for s in MK_02_cluster MK_03_classes_groups MK_04_suspected_artefacts; do run $M1/$s.py --projected; done
for s in $MP/MP1_03_cluster_rule.py $MP/MP1_04_input.py $MP/MP1_05_projection.R $MP/MP1_06_merge.py $M2/MS_11_pc_cd45neg.py tests/MS_R11_check.R; do run $s; done
for s in $S/SP_00_input_exclusions.py $S/SP_01_spigelman_association.py tests/SP_R01_check.R $S/SP_09_nk_marker_trm.py tests/SP_R09_check.R $S/SP_11_expression_zscore.py tests/SP_R11_check.R \
  $S/SP_14_decomposition_cd94.py tests/SP_R14_check.R $B/NB_01_b_cells_per_sample.py $B/NB_02_follicle_spigelman.py tests/NB_R01_check.R tests/NB_R02_question2.R \
  $C/NF_01_readouts_ad0_ad1.py $C/NF_02_spigelman_L3.py $C/NF_02b_nkmarker_spigelman_L3.py $C/NF_05_ar_er_sex.py $C/NF_03_figures.py $C/NF_06_b_like_cd4.py $C/NF_07_ranked_results.py \
  tests/NF_R01_check.R tests/NF_R06_check.R tests/NF_R07_check_prism.R; do run $s; done
for s in 04_mac/f_spigelman/MSP_01_spigelman_mac.py tests/MSP_R01_check.R 04_mac/f_spigelman/MSP_02_robustness_figures.py 04_mac/f_spigelman/MSP_03_run_diagnostics.py 04_mac/f_spigelman/MSP_03b_figure_excel.py \
  tests/MSP_R03_check.R 04_mac/g_adenoma_vs_normal/MAN_01_adenom_normal.py tests/MAN_R01_check.R 05_spigelman_groups/SG_01_groups_2x2.py tests/SG_R01_check.R; do run $s; done
for s in $(grep -oE '[A-Z]{2}_0[0-9][a-z]?_[a-z0-9_]+|ES_R0[0-9]_[a-z_]+' 06_figures_tables/run_figures_tables.sh | awk '!x[$0]++'); do
  if [ -f 06_figures_tables/$s.py ]; then run 06_figures_tables/$s.py; else run tests/$s.R; fi; done
for s in ADD_01_four_groups ADD_R01_four_groups ADD_02_mac_cd45_gate_sensitivity ADD_03_age ADD_R03_age ADD_04_cd45ra_state ADD_R04_cd45ra_state ADD_05_gate_composition ADD_R05_gate_composition ADD_06_mac_dead_fraction ADD_R06_mac_dead_fraction ADD_07_exhaustion_heatmap ADD_08_t_lineages_pct_t ADD_R08_t_lineages_pct_t ADD_09_follicle_criterion ADD_12_mac_without_follicle_suspect ADD_R12_mac_without_follicle_suspect ADD_13_run_balance ADD_R13_run_balance; do
  if [ -f 07_additional_analyses/$s.py ]; then run 07_additional_analyses/$s.py; else run tests/$s.R; fi; done
run 07_additional_analyses/run_mac_run_sensitivity.sh reference_only; run 07_additional_analyses/run_mac_run_sensitivity.sh all_subsets
echo "$n steps, $bad with problems"; exit $((bad > 0))
