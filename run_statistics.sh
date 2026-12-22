#!/bin/bash
# All sample-level steps of both panels from existing cell-level results (after 02a_nkt_analysis and 04_mac merge), in the order of their dependencies.
set -euo pipefail
cd "$(dirname "$0")"
bash 03_nkt_spigelman/run_nkt_spigelman.sh
bash 02_nkt_analysis/b_bcells_follicle/run_nkt_bcells.sh
bash 02_nkt_analysis/c_final/run_nkt_final.sh
bash 04_mac/run_mac.sh statistics
bash 05_spigelman_groups/run_spigelman_groups.sh
bash 06_figures_tables/run_figures_tables.sh
bash 07_additional_analyses/run_additional.sh
