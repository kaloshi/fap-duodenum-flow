# Pipeline

What is done, in which order, with which parameters, and where a person decides. Commands are in [`REPRODUCE.md`](REPRODUCE.md), one entry per script in
[`SCRIPTS.md`](SCRIPTS.md), the way from each figure and table to its script in [`FIGURES_TABLES.md`](FIGURES_TABLES.md). Boxes with double braces are manual steps.

```mermaid
flowchart TD
  subgraph NKT[NK/T panel]
    R1[raw FCS: stained + paired unstained] --> U1[AV_84 AutoSpectral<br/>two spectra sets]
    U1 --> U2[AV_87 V7MIX] --> U3[AV_92 FINAL<br/>fixed channel rule] --> K1[QN_03 FINAL_K<br/>residual-spillover matrix]
    U1 --> W1[AV_75 FlowJo copies, AV_81 workspace] --> M1{{manual gates in FlowJo}} --> G1[GS_01 gate per event]
    G1 --> C1[CL_01 artefact clusters] --> A1[AN_01-AN_05 FlowSOM, gates]
    K1 --> A1 --> A2[AN_08-AN_24 sublineages, ILC,<br/>expression, IE-TRM]
    A2 --> S1[SP_00-SP_14 Spigelman]
    A2 --> B1[NB_01/02 B-like cells,<br/>denominator L3]
    B1 --> F1[NF_01-NF_07 final readouts and tests]
    S1 --> F1
  end
  subgraph MAC[MAC panel]
    R2{{instrument unmixing and export}} --> E1[ME_06 WS / WS_AF] --> E2[ME_09/10 WS_F1<br/>AF choice per marker] --> Q3[QM_03 WS_F1_K1220V<br/>residual-spillover matrix]
    R3[raw FCS] --> E0[ME_02 AutoSpectral] --> E1
    E0 --> GA[MB_03 GATE2] --> M3{{manual CD45 gate}} --> C2[MC_01 CD45 events] --> K2
    Q3 --> H1[MH_01 copies] --> M4{{manual gate for dead cells}} --> K2[MK_01-04 stage 1:<br/>Leiden per run]
    K2 --> D1{{decision on suspicious clusters}} --> S2[MS_00/02 stage 2:<br/>cyCombine, FlowSOM]
    S2 --> D2{{metacluster groups}} --> S3[MS_05 sub-clusters] --> D3{{fine-cluster labels}} --> S4[MS_10 final labels]
    K2 --> P1[MP1_* projected run] --> S5[MP1_06 merged tables]
    S4 --> P1
    S4 --> S5 --> T1[MSP_* Spigelman] --> T2[MAN_01 adenoma vs normal]
  end
  F1 --> SG[SG_01 groups x tissue]
  T2 --> SG --> ES[ES_*, HM_* figures and tables] --> AD[ADD_* additional analyses]
```

## Design and data

* Per patient one adenoma (Ad1) and one normal mucosa sample (Ad0); per sample one stained and one unstained tube in the same plate column.
* Wells: NK/T stained `E<nn>`, MAC stained `D<nn>`, unstained `F<nn>`. Run, well, donor code and tissue are read from folder and file names.
* Sample code: `R<run>_<well>`.
* Excluded patients (cohort file) are left out of all sample-level results. Unmixing, gating, clustering and thresholds use all measured samples.

## NK/T panel

**Unmixing** (per run, `run_nkt_unmixing.sh`). Three steps lead to the version used for the analysis (`FINAL_K`):

1. Two AutoSpectral versions: `V7_187_DT3` (V7 spectra; autofluorescence (AF) library learned with G2P2 spectra; library deflated against TCRγδ, Lineage, c-kit)
   and `G2P2_187_DT` (G2P2 spectra; deflated against TCRγδ). Settings: `get.af.spectra` with `som.dim = 10`, `refine = TRUE`;
   `unmix.autospectral.rcpp` with `pipeline = "joint"`, `cell.weight = TRUE`, `noise.floor = 125`.
   The AF library of a **stained** sample is learned from the **complete** paired unstained sample. The unstained sample is split into even events (half A) and
   odd events (half B). Half A only provides the library for unmixing half B, and half B serves as negative control. Half B is therefore not fully
   independent of the library of the stained sample.
2. `V7MIX`: six markers (`v7mix_without_af`) are replaced by cell-wise weighted least squares without AF (V7 spectra). All other channels stay AutoSpectral with AF.
   `FINAL`: ten markers (`final_from_g2p2`) come from `G2P2_187_DT`, all others from `V7MIX`. Both lists are in `config/nkt_channel_rules.yml`; they were fixed on
   separate learning samples.
3. `FINAL_K`: one residual-spillover matrix for all runs, `X_new = X (I + K)^-1` (`config/nkt_residual_spillover_K.json`).

**Gates.** Cells → singlets → CD45+ leukocytes → live → lymphocytes, drawn per sample in FlowJo on version `G2P2_187_DT`. All versions contain the same events in the
same order, so a gate is transferred as a list of event numbers. FlowKit reads the gates; CytoML reads them a second time.

**Artefact clusters** (`CL_01`). k-means on all gated events: k = 60, `n_init` = 4, seed 20261021, at most 1,500 cells per sample for training. A cluster is removed if
(a) at least 20 % of its events have three or more strongly negative markers (asinh < −1), or (b) CD45 < 0.35 × and AF > 3 × the T-cell median, or
(c) CD45 < 0.2 × the T-cell median.

**Clustering.** Lineage-negative cells (asinh(x/6000) ≤ 1), samples with at least 300 cells. FlowSOM (Python, 10 × 10 nodes, seed 20261021) separately for CD3+ and CD3− cells,
trained on at most 1,500 and 600 cells per sample (`AN_02`); Ward linkage of the node medians into 24 and 16 metaclusters (`AN_03`). Lineage, viability, CD45, CD3, NKp80,
FOXP3, CXCR5, CD223 and granzyme B are not used for clustering.

**Sublineages** (`AN_08`, cell-wise). Each T-cell node gets its lineage (CD4, CD8, γδ, double-positive, IEL-like) from the majority of its cells. Within the lineage the rules are,
in this order:

| Lineage | Rule | Sublineage |
|---|---|---|
| CD4 | FOXP3+ CD127− (only samples without FOXP3 artefact) | Treg |
| CD4 | CD69+ CD103+ | CD4 Trm CD103+ |
| CD4 | CD45RA+ CD45RO− | CD4 CD45RA+RO− |
| CD4 | all others | CD4 memory |
| CD8 | CD69+ CD103+ | CD8 Trm |
| CD8 | CD45RA+ CD45RO− | CD8 CD45RA+RO− |
| CD8 | CD69+ / CD69− | CD8 CD69+CD103− / CD8 CD69− |
| CD3− | CD56+ CD94+ TCRγδ− CD4− | NK |
| CD3−, and CD3 not above the unstained sample | CD127+ CD94− CD4−, then CRTH2 and NKp44 | ILC2, ILC3 NKp44+, ILC NKp44− |

Thresholds of the CD3− rules: 99.5th percentile of the paired unstained sample in the scatter window of the stained sample.

**IE-TRM** (`AN_24`). CD8 Trm that are CD94+, CD39+ and CD103-high. Thresholds per run: two-component Gaussian mixture (scikit-learn, `n_init` = 3, seed 20261023), point of equal
posterior between the two means. At least 30 CD8 Trm per sample. The IE-TRM definition is operational and specific to this project.

**Denominator.** B-like cells (Lineage+ HLA-DR+ CD3−) are added to the Lineage-negative lymphocytes: L3 = all lymphocytes including B-like cells (`NB_01`). Samples with at least 5 % B-like
cells are flagged as follicle-suspect. They stay in the main analysis, and a sensitivity analysis leaves them out.

**T-cell lineages as % of T cells** (`ADD_08`). Same clusters, samples and pairs as the main analysis; only the denominator is different (all CD3+ cells of the sample). The five lineages add up to 100 %.

**Gating example** (`ADD_10`; MAC panel: `ADD_14`). The figures of the manual gates and of the threshold gates show one sample. It was chosen by these criteria: normal mucosa, not follicle-suspect, no FOXP3 staining
artefact, distinct population of dead cells. It illustrates the gates and is not evidence for a result.

## MAC panel

**Unmixing.** Basis is the unmixing of the instrument software (`WS`). `WS_AF` subtracts per cell the best-fitting AF spectrum from the AutoSpectral library (spectra set SL), mapped into the
marker space of the instrument unmixing. The AF spectrum and its abundance are chosen with a Python translation of the joint pipeline of AutoSpectral 1.8.0, in which the numerator of
the abundance uses the detector weight w instead of w² (`autospectral_joint.py`, licence AGPL-3.0-or-later); the AF library itself comes from AutoSpectral 1.8.7. One learning run decides per marker which version is used (`ME_09`); the result is `WS_F1`. The residual-spillover matrix gives
`WS_F1_K1220V`. The helper version `GATE2` (AutoSpectral with single-stain spectra V3) is used only to draw the CD45 gate.

**Events.** Manual CD45 gate; all CD45+ events plus at most 20,000 other single cells per sample (seed 0, weighted). Manual gate for dead cells (`LD` in the reference runs,
`viable` in the projected run).

**Stage 1** (per run, `MK_*`). Arcsinh with a cofactor per run and marker: max(150; 5 × robust SD of the mirrored negative values ÷ 2). Scaling (maximum 6), 15 principal components,
15 neighbours, Leiden (resolution 1.0, seed 0, igraph implementation called through Scanpy). Each **cluster** gets a class: plasma cell, artefact, dead (at least 50 % of its events in
the gate for dead cells), leukocyte, debris, epithelium/parenchyma, unassigned. Whole dead *clusters* are excluded, not single dead cells. Suspicion patterns V1–V8 are shown to the analyst, who
decides on exclusion.

**Stage 2** (reference runs together, `MS_*`). 25 type markers, scaling between the 1st and 99th percentile, cyCombine batch alignment (batch = run, 8 × 8, `scale`, seed 1234), FlowSOM (R) 10 × 10,
ConsensusClusterPlus with 20 metaclusters (100 repetitions, `pItem` = 0.9, hierarchical clustering with average linkage, seed 1234). The analyst assigns the metaclusters to groups. The B compartment (8 × 8 nodes) and the myeloid
compartment (6 × 6 nodes) are clustered again on **uncorrected** values (k = 22 each). Marker positivity for the profiles: Gaussian mixture per run, compartment and marker. The analyst assigns lineage and
subset to each fine cluster, with a reliability level (robust, lineage only, descriptive).

**Projected run** (`MP1_*`). A run can be added without refitting: stage 1 is calculated as for the other runs, suspicious clusters are handled by fixed categories, and cells receive the
label of the majority of their k = 15 nearest reference cells, first the metacluster (after cyCombine) and then the fine cluster. Only its main lineages and ratios enter the main analysis; subsets
with this run are a sensitivity analysis (`run_mac_run_sensitivity.sh`).

**Plasma cells without CD45** (`MS_11`) are counted as a separate, descriptive category.

## Why it is done this way

Each point names the decision, the reason and the script. What was not predefined is marked as such.

**Design**

* **Pairs of one patient.** Patients differ strongly in age, genotype and severity. Comparing adenoma and normal mucosa of the same patient removes these differences. Both samples of a patient were always
  measured in the same run, so that run differences cannot create a difference between the tissues; they can disturb comparisons *between* patients, which is why `MSP_03`, `SP_11` and `ADD_13` look at runs.
* **One value per sample, not per cell.** Cells of one sample are not independent. Testing cells would give very small p values without more patients.
* **Per cent of a stated denominator.** Biopsies differ in size and yield, so absolute numbers cannot be compared. A share of all lymphocytes falls if another population grows; therefore T-cell
  sublineages are also given as % of T cells or of CD8 Trm.

**Unmixing**

* **What it does.** The instrument records each cell with many detectors, and each detector receives light of several dyes. Unmixing calculates the amount of each marker from the known spectra of the dyes.
  All later steps use these amounts; an error here would be carried into every result.
* **Autofluorescence from the own unstained sample** (`AV_84`, `ME_02`, `ME_06`). Cells of the gut mucosa glow by themselves, differently in each biopsy. This light can look like a weak marker. The spectrum is
  therefore learned from the unstained tube of the same sample.
* **Unstained sample split into two halves.** One half provides the spectra, the other is the negative control. With one and the same half for both, the negative control would look too clean.
* **Different versions per marker** (NK/T: `AV_87`, `AV_92`; MAC: `ME_09`). Removing autofluorescence sharpens some markers and damages others. The better version was chosen per marker on separate learning
  samples, by separation of positive and negative cells and by false signal on cells that cannot carry the marker. The rule is fixed in `config/` and not chosen per sample or per tissue.
* **Instrument unmixing as the basis of the MAC panel.** The basis was chosen per panel by technical criteria (false signal on cells known to be negative, position of the negative populations). The panels
  are analysed separately and never compared with each other, so they can use different methods.
* **One residual-spillover matrix per panel** (`QN_03`, `QM_03`). Small remaining errors between neighbouring dyes are corrected with the same matrix in all samples, because an adjustment per sample could create
  differences between samples.

**Selection of cells**

* **Manual gates** (`GS_01`, `MC_01`). Debris, doublets and dead cells are best recognised by eye in scatter plots. The gates are saved in the workspace and applied by code, so that the step can be repeated exactly.
* **Artefact clusters** (`CL_01`). Aggregates and strongly autofluorescent events lie inside the manual gates, but have marker combinations that no cell type has. They are found with fixed criteria, not by eye.
* **Dead cells as clusters instead of one threshold** (MAC, `MK_03`). The viability signal of living cells rises with side scatter, so that living myeloid cells lie next to the dead cells and a single threshold would
  remove them. The gate `LD` is therefore drawn per sample, and a cluster is removed if at least half of its events lie in this gate. In the NK/T panel, which is restricted to lymphocytes, the live gate is sufficient.
  `ADD_02` repeats the analysis without individual dead cells.
* **Events outside the CD45 gate** (MAC, `MC_01`). Mature plasma cells lose CD45 and would be missed by a CD45 gate. A random sample of the other events is added and weighted, so that it stands for all of them.
* **Minimum numbers of cells.** A percentage from a few cells is mostly chance. Samples or populations below the limit are missing (NA), not zero.

**Clustering and populations**

* **Clustering first, gates as a check.** Main lineages come from clustering, which uses all lineage markers at once. The gates with fixed thresholds (`AN_05`) use no cluster information and are
  therefore a check of the clustering, not a second main analysis.
* **CD3⁺ and CD3⁻ cells separately** (`AN_02`). If both were clustered together, the larger group would take most of the clusters.
* **Equal numbers of training cells per sample.** Otherwise large samples would determine the clusters.
* **Sublineages with thresholds instead of sub-clustering** (NK/T, `AN_08`). CD69, CD103 and CD45RA are part of the clustering, but they
  change gradually within a lineage, so that cluster borders for them depend on the clustering. A fixed rule per cell gives a definition that is the same in all samples and can be stated in one line.
* **Thresholds of ILC from the unstained sample** (`AN_08`, `AN_11`). For markers without a visible gap between negative and positive cells, a threshold cannot be read from the distribution. The 99.5th percentile of the own unstained sample
  is an external limit. `AN_08` requires CD3 below the valley between CD3⁻ and CD3⁺ cells and also below this limit, to exclude T cells with weak CD3. `AN_11` uses only the limit of the unstained sample (alternative CD3⁻ criterion; `streng` in the column names). `AN_11` checks how much the result depends on the valley threshold; as both definitions use the limit of the unstained sample, it is not an independent confirmation. Its tests form a family of their own (F5 instead of F3), so that q values of the two are not directly comparable. `AN_12` shows the CD3⁻ cells without any threshold.
* **IE-TRM with thresholds per run** (`AN_24`). CD94, CD39 and CD103 vary in brightness between runs. The mixture model finds the limit between dim and bright cells within each run, without knowing the tissue.
* **Two stages in the MAC panel.** Clustering per run first removes debris and dead clusters, which differ between runs. Only leukocytes are then clustered together. cyCombine aligns the runs for the main lineages; it knows
  only the run, not the tissue. The subsets are clustered on uncorrected values, because the correction can wipe out weak real differences.
* **One run projected** (`MP1_*`). It became available after the clusters had been labelled. A new clustering would have changed all labels; therefore its cells receive the label of the most similar reference cells. As this is
  less certain for small subsets, they enter only a sensitivity analysis.
* **Reliability levels and run-dominated subsets.** Subsets with an unclear marker profile form a family of their own (FC*), so that they do not influence the correction of the robust ones. Subsets with at least 80 %
  of their cells from one run are marked, because a difference between runs could produce them.

**Follicles**

* **Why.** A biopsy that hits a lymphoid follicle contains many B cells. All other lymphocytes then make up a smaller share, although their number has not changed.
* **Criterion only in the NK/T panel** (`NB_01`, at least 5 % B-like cells). There, B-like cells are part of the denominator L3. In the MAC panel, B cells are a readout themselves, and a criterion based on them would be circular;
  the flag is transferred from the NK/T panel, because both panels were stained from the same cell suspension (`ADD_12`).
* **Kept in the main analysis.** A follicle is normal tissue and not a measurement error. The analysis is repeated without these samples (`NF_01`, `SG_01`, `ADD_08`, `ADD_12`).

**Statistics**

* **Rank tests.** Cell shares are often skewed and can contain outliers and zeros. The Wilcoxon, Mann-Whitney and Spearman tests use ranks and need no normal distribution.
* **Families for the correction.** Many populations are tested, so some would fall below 0.05 by chance. Benjamini-Hochberg limits the expected share of false findings. Populations that answer one question form a family.
* **Effect size with interval.** A p value does not say how large a difference is. The rank-biserial correlation runs from −1 (lower in adenoma in all pairs) to +1.
* **Two groups of Spigelman stages.** Two groups instead of five stages give more patients per group and one comparison per readout.
* **Exploratory analyses** (Spigelman parameters, age, expression). They are not used for confirmatory statements. `NF_03` compares the share of tests below 0.05 with the 5 % expected by chance; `MSP_03` tests whether an
  association also exists within the runs; `ADD_03` whether age explains it.
* **Not predefined, added after the main analysis:** F7 (`ADD_08`, T-cell lineages as % of T cells), `ADD_12`, the plasma cells without CD45 (`MS_11`).

## Statistics

* **Adenoma vs normal:** Wilcoxon signed-rank test, two-sided. Exact for n < 50 without ties or zeros, otherwise normal approximation with continuity correction.
  Effect size: matched-pairs rank-biserial correlation, 95 % percentile bootstrap interval (2,000 resamples, seed 20261113 for NK/T and 20261114 for MAC, random matrix shared by Python and R).
* **Spigelman parameters** (exploratory; seven parameters per patient, `config/clinical_spigelman_columns.txt`): Spearman correlation (asymptotic, n ≥ 10) or Mann-Whitney U (at least 5 per
  group), separately for normal mucosa, adenoma and the difference.
* **Spigelman groups** (0–II vs III–IV) × tissue: paired tests within the groups, unpaired tests between them, interaction = comparison of the differences.
* **Four groups** (`ADD_01`): Kruskal-Wallis and Dunn tests; Cliff's delta with BCa bootstrap interval (seed 1234). The column `eta2_H` is η² = (H − k + 1) / (n − k) with the Kruskal-Wallis statistic H,
  k = 4 groups and n samples. These tests treat the two samples of a patient as independent, so paired tests are
  reported next to them.
* **Sex** (`AN_24`, descriptive): Mann-Whitney U; exact if the smaller group has at most 8 values without ties (default of SciPy), otherwise normal approximation.
* **Age** (`ADD_03`): Spearman, and partial Spearman correlation (regression on ranks).
* **Table A** (`ES_03`): Mann-Whitney U, Fisher's exact test for sex, Fisher's exact test for r × c tables (Freeman-Halton) for the run, with 100,000 Monte Carlo permutations (seed 20261113).
* **Multiplicity:** Benjamini-Hochberg within families defined in the scripts. NK/T: F1 gated populations, F2 lineages, F3 sublineages, F4 IE-TRM, F5 ILC with the alternative CD3⁻ criterion, F6 CD45RA state,
  F7 main T-cell lineages as % of T cells (`ADD_08`; additional family, not predefined). MAC: FA main lineages,
  FB ratios, FC robust subsets, FC* descriptive subsets.
* **Samples:** NK/T at least 300 evaluable cells; MAC at least 500 CD45+ cells; ratios at least 20 cells in the denominator.

R 4.6.0 changed the default of `wilcox.test()` for small samples with ties. The R checks therefore state `exact` explicitly.

## Checks in R

Each script in `tests/` compares an own calculation with the Python tables, prints `CHECK PASSED` or `CHECK FAILED` and ends with exit status 1 on failure, so that the runner stops. The tolerance is 1e-9, missing values
and the number of rows must agree. Wider tolerances, written in the scripts, apply where the second program cannot give the same numbers:

| Check | Reason | Tolerance |
|---|---|---|
| `GS_R01`, `MB_R02`, `MC_R00`, `MH_R01`, `AV_83` | CytoML and FlowKit differ in single events at gate borders | 0.1 to 2 % of the events |
| `AN_R05` (part 2), `AN_R11`, `CL_R01` | start from the gates read by CytoML | medians 0.05 to 0.2 percentage points; p and q values within 0.02 to 0.03 |
| `AN_R24` | mclust instead of scikit-learn for the mixture thresholds | correlation ≥ 0.8, median difference ≤ 2 percentage points; the test itself 1e-9 |
| `MK_R03`, `MK_R04` | gates from CytoML; thresholds from few events above the 99.5th percentile | thresholds 20 %, cluster classes and patterns equal in ≥ 98 % |
| `MSP_R03` | own random permutations | p values within 0.02 |

## Manual steps

| Step | Tool | Input | Result | Used by |
|---|---|---|---|---|
| M1 NK/T gates | FlowJo | workspace of `run_nkt_workspace.sh` | workspaces with cells → singlets → CD45+ → live → lymphocytes | `GS_01` |
| M2 instrument unmixing (MAC) | ID7000 software | raw data, single stains | `MAC_WLSM_Sony/<run folder>/... WLSM.fcs`; weighted least squares, without AF | `ME_06` |
| M3 CD45 gate (MAC) | FlowJo | workspace of `run_mac.sh gate2` | workspace with gate "Leukozyten CD45+" → `FAP_REF_MAC_WSP_CD45` | `MC_01`, `MK_01` |
| M4 gate for dead cells (MAC) | FlowJo | workspaces of `run_mac.sh live_gate_files` and `projected_gate_files` | gate `LD` below "CD45+ Ihr Gate" → `FAP_REF_MAC_WSP_LD`; gate `viable` → `FAP_REF_MAC_WSP_PROJECTED` | `MH_02`, `MP1_01` |
| M5 residual-spillover matrices | pages of `QN_01`, `QM_01` | unmixed data | matrices K; the ones used are in `config/` | `QN_03`, `QM_03` |
| M6 suspicious clusters | heat maps `MK_03`, table `MK_04` | stage 1 | `mac_stage1_clusters.yml` | `MS_00` |
| M7 metacluster groups | `MS_04_profil_meta20.png` | stage 2 | `mac_metaclusters.yml` | `MS_05a` |
| M8 fine-cluster labels | heat maps of `MS_06`, literature | stage 2 | `mac_fine_clusters.yml` | `MS_10` |
| M9 FOXP3 artefact | list of `AN_01b` | NK/T | `foxp3_artefact_samples` in the cohort file | `AN_02` onwards |

**How K is set (M5).** The page shows marker pairs of gated cells and a line for the expectation without residual spillover (the level of source-negative cells). The analyst moves k until the median of the target-negative
cells is flat across the brightness of the source, for pairs with spectral overlap only, and stops where the corrected source spectrum would fall below zero. Artefact cells are not used for adjustment. One matrix is
used for all runs. The pages contain cell data: open them locally and do not share them.

**Reference inputs from method development** (not part of this repository): reference spectra V7, G2P2 (NK/T), V3, SL (MAC), positivity thresholds of the NK/T panel, template FCS files.

## Known limitations

* **Treg in samples with the FOXP3 artefact.** FOXP3 is not evaluable there, but the default setting keeps the value 0 for Treg instead of NA, because the original analysis did so.
  `treg_artefact_as_na: true` in `config/settings.yml` treats them as missing in all later steps. Use it for new data.
* **IE-TRM as % of L3** is not set to missing in samples with fewer than 30 CD8 Trm, while % of T cells and % of CD8 Trm are.
* **Bootstrap size.** `bootstrap_columns` must be at least the number of pairs. Changing it changes the random numbers and slightly the intervals.
  The intervals also depend on the order of the pairs in `AN_04_paare.csv` (run, then donor code of the file name as text without leading zeros); tests and effect sizes do not.
* **Platform.** The MAC clustering of both stages depends on the last floating-point digits. See [`REPRODUCE.md`](REPRODUCE.md#what-can-be-expected).
* **Mixture thresholds** of the IE-TRM depend on the implementation: scikit-learn and mclust give different cut-offs. The scikit-learn values are the ones used.
* Run (batch) is not adjusted for in the tests. `MSP_03` and `SP_11` report run diagnostics.
