# From each figure and table of the thesis to the script

Every figure and table of the thesis, with the scripts that calculate the values and the file that shows them. Whoever has the original FCS files and the reproduction package
([`REPRODUCE.md`](REPRODUCE.md), section 5) obtains these files with `reproduce_original.sh`; only the two gating examples are started by hand.

How to read the table:

* **Values**: script that calculates the numbers, in the order in which they build on each other. The reasons for the methods are in [`PIPELINE.md`](PIPELINE.md#why-it-is-done-this-way).
* **File**: below `FAP_WORK_ROOT`. `NKT/…` and `MAC/…` are sub-folders of `06_figures_tables/`, `add/` stands for `07_additional_analyses/`.
* **Layout**: some figures of the thesis were assembled from several files, or drawn again in GraphPad Prism from the workbooks `NKT_Prism_Werte_labelled.xlsx`, `MAC_Prism_Werte_labelled.xlsx`
  and `*_with_age.xlsx`. Values and tests are the same; colours, order of panels and wording can differ. Names: [`GLOSSARY.md`](GLOSSARY.md#names-in-the-thesis).

## Main figures and table

| Thesis | Content | Values | File |
|---|---|---|---|
| Table 1 | patients and samples by Spigelman stage | `SP_01`, `MSP_01`, `ES_03`, age row `ADD_03`; age and sex between runs `ADD_13` | `06_figures_tables/Tabellen/Tabelle_A_Patientencharakteristik.xlsx`, `add/run_balance/ADD_13_run_balance.csv` |
| Fig. 1 | drawing of the small intestine | none (no data) | – |
| Fig. 2A | manual gates, NK/T | `GS_01` | `add/gating_example/Fig_pregating` (`ADD_10`, by hand) |
| Fig. 2B, C | UMAP by lineage and by tissue | `AN_02`, `AN_08` | `NKT/5_Annotation/N01_UMAP_Hauptlinien`, `N05_UMAP_nach_Gewebe` |
| Fig. 2D | heat map of the sublineages | `AN_08`, `HM_01` | `NKT/5_Annotation/N03_Heatmap_sublineages` |
| Fig. 3 | main lineages, % of lymphocytes | `NB_01`, `NF_01` (family F2) | `NKT/1_Metriken_Adenom_vs_normal/M04_F2_Linien_pct_L3` |
| Fig. 4A–C | CD8 TRM and IE-TRM | `AN_24`, `NF_01` (F4) | `…/M03_F4_IE-TRM` |
| Fig. 4D, E | other T-cell sublineages | `AN_08`, `NF_01` (F3) | `…/M06_F3_Sublinien_pct_L3` |
| Fig. 5A–E | NK markers on IE-TRM and other CD8 TRM | `SP_09` | `…/M08_NK-Rezeptor_IE_vs_nonIE`, `NKT/10_Supplement_NK_exhaustion/Fig_NK_character` (`HM_03`) |
| Fig. 5F | association with the Spigelman parameters | `SP_14`, `NF_07` | `NKT/3_Assoziationen_Spigelman/A02_ranked_Spigelman` |
| Fig. 6 | populations by Spigelman stage | `SG_01` | `NKT/2_Spigelman_Gruppen_x_Gewebe/G01_…`, `G02_…` |
| Fig. 7 | age, main populations | `ADD_03` | `NKT/8_AddOn_Alter/L02_rho_Alter_alle_Kennwerte` (selected rows) |
| Fig. 8 | ILC sublineages | `AN_08`, `NF_01` (F3) | `…/M06_F3_Sublinien_pct_L3` |
| Fig. 9A | manual gates, MAC | `MC_01` | `add/gating_example/Fig_mac_gating` (`ADD_14`, by hand) |
| Fig. 9B, C | UMAP by lineage and by tissue | `MS_02`, `MS_10` | `MAC/5_Annotation/N01_UMAP_Hauptlinien_final`, `N08_UMAP_nach_Gewebe` |
| Fig. 9D | heat map of the main lineages | `MS_10`, `HM_02` | `MAC/5_Annotation/N00_Heatmap_main_lineages` |
| Fig. 10 | main lineages, % of leukocytes | `MAN_01` (FA) | `MAC/1_Metriken_Adenom_vs_normal/M01_Hauptlinien_und_Verhaeltnisse_Ad1_vs_Ad0` |

## Supplementary figures

| Thesis | Content | Values | File |
|---|---|---|---|
| S1A, B | UMAP by fine cluster and by run | `AN_03`, `AN_08` | `NKT/6_Supplement_Vorclustering/V01_UMAP_Feincluster_FlowSOM`, `V06_UMAP_nach_Run` |
| S1C | heat map of the fine clusters | `AN_03`, `HM_01` | `NKT/5_Annotation/N04_Heatmap_clusters` |
| S2 | follicle criterion | `NB_01`, `NB_02` | `add/follicle_criterion/Fig_follicle_criterion` (`ADD_09`) |
| S3 | main T-cell lineages, % of T cells | `ADD_08` (F7) | `add/t_lineages_pct_t/Fig_T_lineages_pct_of_T_cells` |
| S4A | composition of the gated populations | `ADD_05` | `NKT/9_Supplement_gated_and_states/S05_gate_composition_by_sublineage` |
| S4B–L | gated populations and states | `AN_05`, `NF_01` (F1) | `NKT/9_Supplement_gated_and_states/S02_…`, `S03_…` |
| S5 | threshold gating | `AN_05` | `add/gating_example/Fig_threshold_gating` (`ADD_10`, by hand) |
| S6A | inhibitory receptors, all populations | `ADD_07` | `add/exhaustion/S_Exhaustion_markers_adenoma_vs_normal` |
| S6B–E | inhibitory receptors on CD8 TRM | `SP_11`, `HM_03` | `NKT/10_Supplement_NK_exhaustion/Fig_exhaustion_CD8Trm` |
| S6F, G | expression by run | `SP_11`, `NF_03` | `NKT/3_Assoziationen_Spigelman/A07_marker_by_run` |
| S7A–H | UMAP of the CD3⁻ cells | `AN_12` | `02a_nkt_analysis/AN_08_Figures/UMAP_CD3neg_subclusters` |
| S7I–M | ILC with the alternative CD3⁻ criterion | `AN_11`, `NF_01` (F5) | `NKT/1_Metriken_Adenom_vs_normal/M05_F5_ILC` |
| S8A–L | associations with the Spigelman parameters | `SP_01`, `SP_11`, `SP_14`, `NF_02`, `NF_07` | `NKT/3_Assoziationen_Spigelman/A02_ranked_Spigelman` |
| S8M–O | Spigelman sum by sex and run, calibration | `SP_01`, `NF_03` | `NKT/3_Assoziationen_Spigelman/A06_Spigelman_vs_Geschlecht_Run_Kalibrierung` |
| S9 | age as confounder, NK/T | `ADD_03` | `NKT/8_AddOn_Alter/L03_Spigelman_mit_ohne_Altersadjustierung` |
| S10 | age, all NK/T populations | `ADD_03` | `NKT/8_AddOn_Alter/L02_rho_Alter_alle_Kennwerte` |
| S11A, C | B compartment: UMAP and heat map | `MS_05`, `MS_10` | `MAC/5_Annotation/N02_UMAP_B-Kompartiment_final`, `N04_Heatmap_B_final` |
| S11B | CD38 against CD45 of plasma cells | `MS_11`, `ES_06` | `MAC/6_Supplement_Vorclustering/V07_Plasmazellen_CD45neg_Vergleich` |
| S12A, C | myeloid compartment: UMAP and heat map | `MS_05`, `MS_10` | `MAC/5_Annotation/N03_UMAP_Myeloid-Kompartiment_final`, `N05_Heatmap_Myeloid_final` |
| S12B | UMAP by run | `MS_02` | `MAC/6_Supplement_Vorclustering/V09_UMAP_nach_Run` |
| S13 | subsets, % of leukocytes | `MAN_01` (FC, FC*) | `MAC/1_Metriken_Adenom_vs_normal/M02_Supplement_Subsets_L`, `M05_…` |
| S14 | main lineages by Spigelman stage | `SG_01` | `MAC/2_Spigelman_Gruppen_x_Gewebe/G01_Hauptlinien_nach_Spigelman-Stadium` |
| S15 | associations with the Spigelman parameters, run diagnostics | `MSP_01`–`MSP_03`, `MSP_03b` | `MAC/3_Assoziationen_Spigelman/A01_Spigelman_run_diagnostics` |
| S16 | age as confounder, MAC | `ADD_03` | `MAC/8_AddOn_Alter/L03_Spigelman_mit_ohne_Altersadjustierung` |
| S17 | age, all MAC populations | `ADD_03` | `MAC/8_AddOn_Alter/L02_rho_Alter_alle_Kennwerte` |

Which single readouts are drawn in `NF_03` and `HM_03` is set in the local file `figure_panels.yml`; the selection of the thesis is part of the reproduction package. In all lists, `G1` of `SP_14` is by definition
identical to the readout "IE-TRM (% of CD8 Trm)".

## Supplementary tables

| Thesis | Content | Values | File |
|---|---|---|---|
| S1 | markers of the panels | none (description) | marker names: `config/nkt_channel_rules.yml`, `04_mac/a_unmixing/mac_functions.py` |
| S2 | NK/T, adenoma vs normal, with and without follicle-suspect samples | `NF_01`, `ADD_04` (CD45RA state), `ADD_08` (% of T cells) | `Tabellen/Tabelle_B_NKT_Statistik_labelled.xlsx` (sheet B1), `add/…/ADD_04_tests.csv`, `ADD_08_tests.csv` |
| S3 | markers on CD8 TRM | `SP_11`, `HM_03` | `NKT/10_Supplement_NK_exhaustion/Table_expression_adenoma_vs_normal_CD8Trm.xlsx` |
| S4 | comparisons within the Spigelman stages; four groups | `SG_01`; `ADD_01` | `05_spigelman_groups/SG_01_kontraste.csv` (sheet B2 of the tables B); `add/…/ADD_01_vierergruppen.csv` |
| S5 | MAC, shares within compartments | `MAN_01` (FB, FC, FC*) | `Tabellen/Tabelle_B_MAC_Statistik.xlsx` (sheet B1) |
| S5, legend | without follicle-suspect samples | `ADD_12` | `add/mac_without_follicle_suspect/` |
| S5, legend | without the projected run; subsets with it | `run_mac_run_sensitivity.sh` | `add/mac_run_sensitivity/{reference_only,all_subsets}/` |
| S5, legend | only events in the CD45 gate, without dead cells | `ADD_02` | `add/mac_cd45_gate/` |
| S6 | families of tests | definition, no calculation | [`PIPELINE.md`](PIPELINE.md#statistics) |

**Checks.** The numbers of samples, percentages and tests are calculated a second time in R (`tests/`, same script number with an `R`; [`PIPELINE.md`](PIPELINE.md#checks-in-r)). Not repeated in R are the clusterings themselves
(`AN_02`, `AN_03`, `AN_12`, `MS_02`, `MS_05`), because another implementation gives other clusters, and the drawing of the figures. `ADD_07` is checked against `SP_11`, `ADD_09` against `NB_02`, and the gating examples
against `GS_01`, `AN_05` and `MC_01`.
