# Reproducing the analysis

Step by step, with the same design and file formats. Methods and reasons are in [`PIPELINE.md`](PIPELINE.md). German names are translated in [`GLOSSARY.md`](GLOSSARY.md).

## 1. Install

Create both environments (`environment/README.md`) and run the synthetic test (`examples/synthetic/README.md`). Continue only if all scripts report `ok`.

## 2. Prepare the data

Expected below `FAP_DATA_ROOT` (R = run number, one digit):

```
NK_Run_R/        E01 ID<code>_Ad0_stained_<...> Raw.fcs    F01 ID<code>_Ad0_unstained_<...> Raw.fcs   ...
MAC_Run_R/       D01 ID<code>_Ad0_stained_<...> Raw.fcs    F01 ID<code>_Ad0_unstained_<...> Raw.fcs   ...
MAC_WLSM_Sony/   <folder of run R>/.../D01 ID<code>_..._stained_<...> WLSM.fcs   (instrument unmixing, manual step M2)
```

* Wells `E` (NK/T stained), `D` (MAC stained) and `F` (unstained); the number gives the pair. `<code>` has four digits, `Ad0` is normal mucosa and `Ad1` adenoma.
* Raw files contain all detector channels (`...-A`), scatter and `TIME`. The detector names must be the column names of the reference spectra.
* MAC raw files need the FCS keyword `$CELLS` with donor code and tissue (`ID<code> ... Ad0` or `Ad1`). `ME_02` uses it to check the pairing of stained and unstained tubes and stops without it.
* The folder pattern of the instrument export is set in `FAP_MAC_WLSM_RUN_GLOB`.

Reference tables (not included in the repository; they must be made with your own controls and samples):

| Variable | Format |
|---|---|
| `FAP_REF_NKT_SPECTRA_DIR` | `V7.csv`, `G2P2.csv`: first column marker, other columns detectors |
| `FAP_REF_MAC_SPECTRA_V3`, `FAP_REF_MAC_SPECTRA_SL` | same format, MAC markers |
| `FAP_REF_MAC_MARKER_FLUOROCHROME` | `marker, fluorochrom`; one row per MAC marker, dye names as in the template FCS file without `-A` |
| `FAP_REF_NKT_THRESHOLDS` | `marker, schwelle` (threshold in asinh(x/6000)) |
| `FAP_REF_NKT_TEMPLATE_FCS`, `FAP_REF_MAC_TEMPLATE_FCS` | one instrument FCS file per panel with the channel names for FlowJo |
| `FAP_REF_CLINICAL_XLSX` | sheet `Spigelman`, names in row 2, columns in `config/clinical_spigelman_columns.txt`. Save it with Excel or LibreOffice; files written by openpyxl crash the R package tidyxl |
| `FAP_REF_AGE_TABLE` | sheet `Alter`, columns `Pseudonym_ID`, `Alter_bei_Entnahme_Jahre` |

Marker names are fixed in the scripts (33 per panel, `common` names as in `config/nkt_channel_rules.yml` and `04_mac/a_unmixing/mac_functions.py`). For another panel, gates, sublineage rules and marker lists must be
adapted; method settings such as K and the channel rule are valid only for this panel and instrument.

## 3. Configure

```bash
cp config/paths.example.env config/paths.env                 # fill in
cp config/cohort.example.yml config/cohort.yml               # fill in
cp config/clinical_sources.example.yml config/clinical_sources.yml
cp -r config/decisions_example config/decisions              # cluster files: replaced during the analysis; figure_panels.yml: selection of panels
set -a; source config/paths.env; set +a
```

**Treg switch.** `treg_artefact_as_na` in `config/settings.yml` decides how Treg is handled in samples listed under `foxp3_artefact_samples`, where FOXP3 is not evaluable:

| Value | Effect |
|---|---|
| `false` (default, as in the original analysis) | Treg stays 0 in these samples, although it was not measured; the cells are counted as CD4 memory |
| `true` (recommended for new data) | Treg is missing (NA) in these samples in all later steps; they are left out of the tests of Treg |

Set it before step 5 of section 4 and do not change it within an analysis. To keep the repository file unchanged, copy it, edit the copy and set `FAP_SETTINGS` to it.

## 4. Run

Every runner calls the R check of a step directly after the step. Output folders are sub-folders of `FAP_WORK_ROOT`. **Existing results are overwritten.** This also applies to the
FCS files of the NK/T unmixing; only the MAC scripts and the FlowJo copies of `MH_01` stop if a file exists. Keep a copy of earlier versions.

### NK/T panel

| # | Command | Output (main files) | Seed, parameters | Time* |
|---|---|---|---|---|
| 1 | `bash 00_unmixing/nkt/run_nkt_unmixing.sh R` for each run | `NK_Run_R_entmischt/FCS/{V7_187_DT3,G2P2_187_DT,V7MIX,FINAL,FINAL_K}` and the same below `FCS_ungefaerbt_B` | channel rule, K in `config/` | 1–2 min per sample |
| 2 | `bash 00_unmixing/nkt/run_nkt_workspace.sh OUT.wsp R [R ...]` | FlowJo workspace with pre-drawn gates | | min |
| 3 | **manual (M1):** check and adjust the gates in FlowJo, save | workspace(s) | | |
| 4 | `bash 01_gating_artefacts/run_gating_artefacts.sh A.wsp [B.wsp ...]` | `01a_nkt_gating/GS_01_zahlen.csv`, `GS_01_mitglied/*.npy`; `01b_nkt_artefacts/CL_01_cluster.csv`, `CL_01_mitglied/*.npy` | 20261021, k = 60 | min |
| 5 | `bash 02_nkt_analysis/a_clustering_populations/run_nkt_analysis.sh` | `02a_nkt_analysis/AN_02_proben.csv` (samples), `AN_03_zuordnung.csv.gz` (metaclusters), `AN_05_*` (gates), `AN_08_zellen_sublinie.csv.gz` (cells), `AN_14_*`, `AN_15_*`, `AN_24_*` | 20261021; IE-TRM 20261023 | 15 min |
|   | **manual (M9):** after `AN_01b`, enter the listed samples in the cohort file and start the runner again | `AN_01b_foxp3_proben.txt` | | |
| 6 | `bash 03_nkt_spigelman/run_nkt_spigelman.sh` | `03_nkt_spigelman/SP_01_alle_tests.csv`, `SP_09_*`, `SP_11_*`, `SP_14_*` | | 5 min |
| 7 | `bash 02_nkt_analysis/b_bcells_follicle/run_nkt_bcells.sh` | `02b_nkt_bcells/NB_01_je_probe.csv`, `NB_02_*` | | 1 min |
| 8 | `bash 02_nkt_analysis/c_final/run_nkt_final.sh` | `02c_nkt_final/NF_01_je_probe.csv` (readouts per sample), `NF_01_ad0_ad1.csv` (tests), `NF_02_*`, figures | 20261113, 2,000 resamples | 5 min |

### MAC panel

All sections: `bash 04_mac/run_mac.sh <section>`

| # | Section | Output (main files) | Seed, parameters | Time* |
|---|---|---|---|---|
| 1 | `autospectral` | `MAC_Run_R_entmischt/FCS/{V3_WLS,V3_AF,SL_WLS,SL_AF}`, `AF/SL_AF/*.csv` | `noise.floor` 125 | 1–2 min per sample |
| 2 | `gate2` | `FCS/GATE2`, FlowJo copies, `MAC_GATE2_to_CD45.wsp` | | min |
| 3 | **manual (M3):** CD45 gate | `FAP_REF_MAC_WSP_CD45` | | |
| 4 | `cd45` | `04c_mac_cd45_events/MC_01_ereignisse.parquet` | 0 | min |
| 5 | `unmixing` | `FCS/{WS,WS_AF,WS_F1}`, `04a_mac_unmixing/ME_09_af_wahl.csv` | learning run from the cohort file | 1 min per sample |
| 6 | `apply_k` (or `spillover_page`, then `apply_k EXPORT.txt` for a new matrix, M5) | `FCS/WS_F1_K1220V` | K in `config/` | min |
| 7 | `live_gate_files` | FlowJo copies and workspace | | min |
| 8 | **manual (M4):** gate `LD` | `FAP_REF_MAC_WSP_LD` | | |
| 9 | `stage1` | `04d_mac_stage1_reference/MK_03_cluster.csv`, `MK_03_run*_heatmap.png`, `MK_04_artefakt_verdacht.csv` | 0, resolution 1.0 | 2 min per run |
| 10 | **manual (M6):** `mac_stage1_clusters.yml` | | | |
| 11 | `stage2_clustering` | `04e_mac_stage2_reference/MS_02_cluster.csv.gz`, `MS_04_profil_meta20.png` | 1234 | 1 min |
| 12 | **manual (M7):** `mac_metaclusters.yml` | | | |
| 13 | `stage2_subclusters` | `MS_05_fein.csv.gz`, `MS_06_*` heat maps | 1234; mixtures 0 | 2 min |
| 14 | **manual (M8):** `mac_fine_clusters.yml` | | | |
| 15 | `stage2_final` | `MS_10_zellen.csv.gz`, `MS_10_je_probe.csv`, `MS_11_je_probe.csv` | | min |
| 16 | `projected_gate_files`; **manual (M4):** gate `viable`; `projected` | `04h_mac_projected_run/` | 1234, k = 15 | 20 min |
| 17 | `merge` | `04d_mac_stage1/`, `04e_mac_stage2/` (all runs) | | 1 min |

If no run is projected (`mac_projected: []`), leave out 16 and 17. `stage2_final` also calculates `MS_11` for the reference runs, which the statistics need. Then set `FAP_STAGE_MAC_STAGE1` and `FAP_STAGE_MAC_STAGE2` to the folders `04d_mac_stage1_reference` and
`04e_mac_stage2_reference`.

### Statistics, figures, tables

```bash
bash run_statistics.sh        # NK/T statistics, MAC statistics, Spigelman groups, figures and tables, additional analyses
bash 07_additional_analyses/run_mac_run_sensitivity.sh reference_only     # MAC without the projected run
bash 07_additional_analyses/run_mac_run_sensitivity.sh all_subsets        # MAC with subsets of the projected run
```

Seeds: MAC statistics 20261114 (bootstrap) and 20261113 (permutations within runs), four groups 1234, NK/T see above. All R checks stop the runner if a tolerance is exceeded
(`PIPELINE.md`, *Checks in R*).

Main results: `02c_nkt_final/NF_01_ad0_ad1.csv`, `04g_mac_adenoma_normal/MAN_01_adenom_normal.csv`, `05_spigelman_groups/SG_01_kontraste.csv`,
`06_figures_tables/` (figures, workbooks, `Tabellen/`), `07_additional_analyses/`.

\* Order of magnitude on a workstation with 16 GB for the process.

### One stage only

Set single stages to existing folders and the stage under test to a new folder:

```bash
export FAP_STAGE_NKT_ANALYSIS=/existing/02a_nkt_analysis FAP_STAGE_NKT_BCELLS=/existing/02b_nkt_bcells \
       FAP_STAGE_NKT_SPIGELMAN=/existing/03_nkt_spigelman FAP_STAGE_NKT_SPIGELMAN_INPUT=/existing/03_nkt_spigelman/input_filtered FAP_STAGE_NKT_FINAL=/new/folder
bash 02_nkt_analysis/c_final/run_nkt_final.sh
```

Some scripts (for example the R checks of the MAC stages) also write into their input stage. Use copies of existing folders, not the only original.

## 5. Reproducing the original results from the original FCS files

The raw FCS files alone are not enough: the analysis also contains manual gates, matrices and analyst decisions, and these cannot be derived from the raw data. They are collected in the
**reproduction package**. Neither the FCS files nor the package are public, because both belong to individual patients. The working group hands them over together.

| You receive | Content |
|---|---|
| raw data folder | `NK_Run_R/`, `MAC_Run_R/`, `MAC_WLSM_Sony/` (instrument unmixing of the MAC panel), as in section 2 |
| reproduction package | `inputs/` spectra, thresholds, template files, FlowJo workspaces with the manual gates |
| | `local/` cohort file, analyst decisions, selection of figure panels, settings of the original analysis (differ from `config/settings.yml` in `cd45ra_state`, used by `ADD_04`) |
| | `clinical/` Spigelman parameters, age and sex per pseudonym, only the columns that are read |
| | `stored/` MAC clusters (`04d_mac_stage1_reference`, `04e_mac_stage2_reference`, `04h_mac_projected_run`), UMAP coordinates |
| | `expected/` result tables of every stage |
| | `RAW_FCS.csv`, `PACKAGE_FILES.csv` checksums, `env.sh` all variables |

Install the environments (section 1), then:

```bash
bash reproduce_original.sh <package> <raw data folder> <new work folder>
```

The script checks that all files are present and unchanged, repeats unmixing, gating, clustering, statistics, figures and tables, and compares all tables with the expected ones
(`<work folder>/analysis/comparison_with_expected.csv`). The raw data folder is only read. Single sections can be given as further arguments, in this order:
`check nkt_raw nkt mac_raw mac statistics compare`. The unmixing (`nkt_raw`, `mac_raw`) takes several hours and must start in a new work folder. FlowJo is not needed.

**One step is not recalculated: the clusters of the MAC panel.** They were calculated on two platforms and depend on the last floating-point digits (see below), and the decision files refer to their numbers. The
script therefore recalculates the MAC panel from the raw files up to the events with the CD45 gate (`mac_raw`), compares these events with the expected ones, and continues with the stored clusters (`mac`). Do not run
`stage1`, `stage2_clustering`, `stage2_subclusters`, `stage2_final` or `projected` in the same work folder; they would overwrite the stored clusters.

The two gating examples are started by hand, because they need the code of one sample: `ADD_10_gating_example.py <sample> <package>/inputs/workspaces/nkt/*.wsp` (NK/T) and
`ADD_14_mac_gating_example.py <sample>` (MAC). Which file belongs to which figure or table: [`FIGURES_TABLES.md`](FIGURES_TABLES.md).

**For the working group: making the package.** Set all variables of `config/paths.example.env` to the original analysis, then

```bash
python tools/reproduction_package.py build <new folder outside the repository> <NK/T workspace> [<NK/T workspace> ...]
```

LibreOffice is needed for the clinical table. Raw file names and tables contain pseudonyms: clarify data protection (consent, ethics vote, data transfer agreement) before handing over, and use a secured way.

### What can be expected

The original analysis used macOS (arm64) for the NK/T panel up to the clusters and for the MAC reference runs, and Linux (x86_64) for the projected run and all statistics. "Tested" in the last
column refers to the change from macOS to Linux. The middle column was tested on Linux for the projected run and `MS_02`; the rest is expected,
because all seeds are fixed.

| Part | Same computer platform | Other platform |
|---|---|---|
| Unmixing | identical | identical except for single events in the last digit of the 32-bit values (tested on one sample per panel) |
| NK/T artefact clusters, FlowSOM (Python), sublineages, thresholds | identical | identical (tested) |
| MAC events and thresholds (`MC_01`, `MK_01`, `MH_02`) | identical | identical; the SSC limit of single samples can move by a few histogram bins, because two minima are equally deep (tested) |
| MAC projected run (`MP1_*`) | identical (tested) | not tested |
| All statistics, from these tables | identical | identical to numerical precision (tested) |
| MAC stage 1, Leiden (`MK_02`), and stage 2, FlowSOM in R (`MS_02`, `MS_05`), of the reference runs | identical | **differs** (tested). Last-digit differences lead to other clusters and another numbering, and then the cluster numbers in the decision files no longer fit. Use the stored assignments, or make the decisions again |
| UMAP | similar | similar; only for display, stored coordinates are reused if present |

FlowSOM and ConsensusClusterPlus development and release versions gave identical MAC clusters on the same platform (`SOFTWARE.md`).

### Comparing results

Compare tables with a tolerance of 1e-9, not by file checksum: FCS headers, PDF and Excel files contain creation times. Missing values must be missing in both tables.

## 6. Before sharing anything

```bash
CHECK_PUBLIC_TERMS=/local/private_terms.txt python tools/check_public.py
```

The local list contains names and all real sample and donor codes, one per line. Result folders contain donor codes (files marked `_intern` and most cell and sample tables) and must not be published.
