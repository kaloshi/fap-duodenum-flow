#!/bin/bash
# MAC panel. Several steps need manual work in FlowJo or an analyst decision in between (docs/PIPELINE.md), therefore the script is split into sections:
#   bash run_mac.sh <section> [argument]
set -euo pipefail
cd "$(dirname "$0")"; PY=${FAP_PYTHON:-python}; T=../tests
cfgrun() { $PY -c "import sys; sys.path.insert(0, '../common'); import fapcfg; print(*fapcfg.runs('$1'))"; }
SECTIONS="autospectral | gate2 | unmixing | spillover_page | apply_k <export.txt> | cd45 | live_gate_files | stage1 | stage2_clustering | stage2_subclusters | stage2_final | projected_gate_files | projected | merge | statistics"
case "${1:?section: $SECTIONS}" in
  autospectral)         # V3 spectra -> basis of GATE2; SL spectra -> AF library per sample
    for r in $(cfgrun mac); do Rscript a_unmixing/ME_02_autospectral.R "$r" "$FAP_REF_MAC_SPECTRA_V3" V3; Rscript a_unmixing/ME_02_autospectral.R "$r" "$FAP_REF_MAC_SPECTRA_SL" SL; done ;;
  gate2)                # gating version GATE2, FlowJo copies, pre-gated workspace for the manual CD45 gate
    $PY c_gating/MB_03_gate2_version.py; Rscript $T/MB_R03_gate2_check.R; A=()
    for r in $(cfgrun mac); do Rscript c_gating/MB_01_flowjo_copies.R "$r" GATE2; A+=("MAC Run $r=$FAP_DATA_ROOT/MAC_Run_${r}_entmischt/FlowJo_GATE2"); done
    $PY c_gating/MB_02_build_wsp.py "${FAP_WORK_ROOT}/MAC_GATE2_to_CD45.wsp" --bis-cd45 "${A[@]}"; Rscript $T/MB_R02_wsp_check.R "${FAP_WORK_ROOT}/MAC_GATE2_to_CD45.wsp" ;;
  cd45)                 # events with the manual CD45 gate (FAP_REF_MAC_WSP_CD45)
    O=$($PY -c 'import sys; sys.path.insert(0, "../common"); import fapcfg; print(fapcfg.stage("mac_cd45"))')
    $PY c_gating/MC_01_events.py "$FAP_REF_MAC_WSP_CD45" "$O"; Rscript $T/MC_R00_manual_wsp_counts.R "$FAP_REF_MAC_WSP_CD45" "$O/MC_R00_zaehlung.csv" ;;
  unmixing)             # instrument unmixing + AF hybrid, AF choice per marker -> WS_F1
    Rscript a_unmixing/ME_06a_af_half_a.R
    for r in $(cfgrun mac); do $PY a_unmixing/ME_06_ws_hybrid.py "$r"; done
    $PY a_unmixing/ME_09_af_choice.py; Rscript $T/ME_R09_af_choice_check.R
    $PY a_unmixing/ME_10_write_ws_f1.py; Rscript $T/ME_R10_ws_f1_check.R ;;
  spillover_page)       # interactive page for residual spillover (contains cell data: open locally, never publish)
    $PY b_residual_spillover/QM_01_build_page.py "${FAP_WORK_ROOT}/QM_page_MAC.html" --fassung WS_F1 ;;
  apply_k)              # text export of the page -> K (the matrix used in this project: config/mac_residual_spillover_K.json)
    if [ $# -gt 1 ]; then K=${FAP_WORK_ROOT}/QM_K.json; $PY b_residual_spillover/QM_02_read_export.py "$2" "$K"; else K=../config/mac_residual_spillover_K.json; fi
    $PY b_residual_spillover/QM_03_apply_K.py "$K" WS_F1_K1220V; if [ $# -gt 1 ]; then Rscript $T/QM_R03_check_K.R "$2" WS_F1_K1220V; fi ;;
  live_gate_files)      # FlowJo copies and workspace for the manual gate "LD" (dead cells), reference runs
    $PY d_stage1_clustering/MH_01_prepare_flowjo_live.py; echo "draw gate LD below 'CD45+ Ihr Gate', then set FAP_REF_MAC_WSP_LD" ;;
  stage1)               # Leiden per run, cluster classes, suspicion patterns
    for s in MK_01_events_thresholds MH_02_read_live MK_02_cluster MK_03_classes_groups MK_04_suspected_artefacts; do $PY d_stage1_clustering/$s.py; done
    for s in MH_R01_wsp_check MK_R03_check MK_R04_check_suspected; do Rscript $T/$s.R; done; echo "decide on suspicious clusters: mac_stage1_clusters.yml" ;;
  stage2_clustering)    # cyCombine + FlowSOM + ConsensusClusterPlus (20 metaclusters)
    $PY e_stage2_subsets/MS_00_input.py; Rscript e_stage2_subsets/MS_02_leukocyte_clustering.R; $PY e_stage2_subsets/MS_04_profile_heatmap.py; echo "assign metaclusters: mac_metaclusters.yml" ;;
  stage2_subclusters)   # compartments, mixture thresholds, sub-clustering, profile labels
    $PY e_stage2_subsets/MS_05a_container_gmm.py; Rscript e_stage2_subsets/MS_05_subcluster.R; $PY e_stage2_subsets/MS_06_labels_umap_heatmap.py; Rscript $T/MS_R06_check_labels.R
    echo "assign fine clusters: mac_fine_clusters.yml" ;;
  stage2_final)  $PY e_stage2_subsets/MS_10_final_assignment.py; Rscript $T/MS_R10_check.R
    # CD45-negative plasma cells of the reference runs (needed by the statistics without a projected run)
    ( st() { $PY -c "import sys; sys.path.insert(0, '../common'); import fapcfg; print(fapcfg.stage('$1'))"; }; S1=$(st mac_stage1_reference); S2=$(st mac_stage2_reference)
      export FAP_STAGE_MAC_STAGE1=$S1 FAP_STAGE_MAC_STAGE2=$S2 FAP_MAC_WITHOUT_PROJECTED=1; $PY e_stage2_subsets/MS_11_pc_cd45neg.py; Rscript $T/MS_R11_check.R ) ;;
  projected_gate_files) # FlowJo copies and workspace for the live gate "viable" of the projected run
    $PY d_stage1_clustering/MH_01_prepare_flowjo_live.py --projected; echo "draw gate viable below 'CD45+ Ihr Gate', then set FAP_REF_MAC_WSP_PROJECTED" ;;
  projected)            # stage 1 of the projected run and projection onto the stage-2 solution
    $PY h_projected_run/MP1_01_events.py; $PY d_stage1_clustering/MK_01_events_thresholds.py --projected; $PY h_projected_run/MP1_02_live_flag.py
    for s in MK_02_cluster MK_03_classes_groups MK_04_suspected_artefacts; do $PY d_stage1_clustering/$s.py --projected; done
    $PY h_projected_run/MP1_03_cluster_rule.py; $PY h_projected_run/MP1_04_input.py; Rscript h_projected_run/MP1_05_projection.R project ;;
  merge)                # merged stage-1/stage-2 tables of all runs
    $PY h_projected_run/MP1_06_merge.py; $PY e_stage2_subsets/MS_11_pc_cd45neg.py; Rscript $T/MS_R11_check.R ;;
  statistics)           # Spigelman associations (exploratory), adenoma vs normal (paired)
    $PY f_spigelman/MSP_01_spigelman_mac.py; Rscript $T/MSP_R01_check.R
    for s in MSP_02_robustness_figures MSP_03_run_diagnostics MSP_03b_figure_excel; do $PY f_spigelman/$s.py; done; Rscript $T/MSP_R03_check.R
    $PY g_adenoma_vs_normal/MAN_01_adenom_normal.py; Rscript $T/MAN_R01_check.R ;;
  *) echo "unknown section; use: $SECTIONS"; exit 2 ;;
esac
