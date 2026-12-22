#!/bin/bash
# NK/T: cell selection, clustering, populations, sublineages, ILC, expression, IE-TRM (Python primary, R independent check).
set -euo pipefail
cd "$(dirname "$0")"; PY=${FAP_PYTHON:-python}; T=../../tests
$PY AN_01_flowsom.py                      # cell selection (manual gate, artefact clusters removed, Lin-), sample list, corrections
$PY AN_01b_foxp3_check.py; Rscript $T/AN_R01b_foxp3.R   # transfer the listed samples to foxp3_artefact_samples in the cohort file, then continue
$PY AN_02_flowsom_two_step.py           # FlowSOM separately for CD3+ (T) and CD3- (N) cells
$PY AN_03_metacluster_ward.py             # Ward metaclusters of the FlowSOM nodes
$PY AN_04_ad0_ad1.py                      # pairs, cluster fractions
$PY AN_05_gated_populations.py; Rscript $T/AN_R05_check.R
$PY AN_08_sublineages_reference_style.py; Rscript $T/AN_R08_check.R
$PY AN_11_ilc_cd127.py; Rscript $T/AN_R11_ilc_cd127.R
$PY AN_12_cd3neg_subclusters.py             # CD3- cells: subclusters and UMAP, descriptive
$PY AN_14_abundance.py; Rscript $T/AN_R14_abundance.R
$PY AN_15_expression.py; Rscript $T/AN_R15_expression.R
$PY AN_24_ie_trm_sex.py; Rscript $T/AN_R24_ie_trm_sex.R
