# Scripts

One entry per script, taken from the script headers. *Stages* are the keys of `common/fapcfg.py` (`STAGES`) whose folders the script reads or writes; *reference inputs* are the
environment variables `FAP_REF_<name>`. File names are the literals in the code (`<…>` = variable part); FCS files are found by run and well.
Column names and some values in the tables are German; see `GLOSSARY.md`.

## NK/T unmixing (`00_unmixing/nkt/`)

**`AV_75_flowjo_copies.R`** – FlowJo copies of the AutoSpectral FCS files in the channel format of the instrument files. Same events in the same order as the raw and AutoSpectral FCS files, so that gates can be transferred to any unmixed version as event indices. Channel names, descriptions and ranges ($PnN, $PnS, $PnR, $PnD) are taken from a template FCS file; AF is stored as "AF-A", "AF Index" is linear. Instrument and sample keywords ($DATE, $BTIM, $CYT, $CYTSN, $SMNO, WELLID, $CELLS, $SRC, $OP, $EXP, $SYS, $TIMESTEP) come from the matching raw file. Usage: Rscript AV_75_flowjo_copies.R &lt;AutoSpectral FCS folder&gt; &lt;raw folder&gt; &lt;output folder&gt; ["halbB" for half B of the unstained samples]  
  *reference inputs:* `NKT_TEMPLATE_FCS`

**`AV_76_check_flowjo_copies.py`** – Independent check (Python/flowio) of the FlowJo copies written by AV_75. For each copy: same number of events and same values as the AutoSpectral source (column by column), channel names/descriptions/ranges = template file, keywords $DATE/$BTIM/$CYT/$SMNO/$WELLID = raw file. Usage: python AV_76_check_flowjo_copies.py &lt;AutoSpectral FCS folder&gt; &lt;raw folder&gt; &lt;copy folder&gt;  
  *reference inputs:* `NKT_TEMPLATE_FCS`  
  *reads:* `* Raw.fcs`, `AS.fcs`

**`AV_81_build_wsp.py`** – Build a FlowJo workspace with all NK/T samples and pre-drawn gates per sample (starting point for manual gating). Samples: FlowJo copies (AV_75), stained and unstained (half B) per run; one group per run and type. Gates per stained sample (own coordinates per sample, freely movable in FlowJo), hierarchy: cells (FSC-A x SSC-A, polygon) -&gt; singlets (FSC-A x FSC-H, band around the H/A ratio) -&gt; CD45+ leukocytes (CD45 x SSC-A, rectangle) →  live (viability x CD45, rectangle)  →  lymphocytes (FSC-A x SSC-A, polygon) - CD45 threshold: 99.5th percentile of CD45 in the paired unstained sample. - Cells: FSC-A from 0.7 x the 0.5th percentile of CD45+ events (debris below), SSC-A from 0.5 x the 0.2nd percentile of CD45+ events. - Singlets: polygon along the H/A ridge (8 size classes, median +/- 3 robust SD of the upper half), below FSC-H saturation. - Live: valley of the arcsinh(viability/6000) distribution of CD45+ singlets to the right of the LEFT main peak; without second peak: peak + 4 robust SD of the left flank. - Lymphocytes: log10 SSC-A below the valley of live CD45+ events, FSC-A 0.5th-99.5th percentile of these cells with a margin. Unstained samples: cells and singlets only (same rules with the scatter of the paired stained sample). Output: &lt;WSP&gt;, &lt;WSP without extension&gt;_gates.csv (gate coordinates and event counts per sample, Python), preview images &lt;...&gt;_vorschau/&lt;sample&gt;.png Usage: python AV_81_build_wsp.py &lt;WSP file&gt; &lt;group name&gt;=&lt;FlowJo folder with gefaerbt/ and ungefaerbt_haelfteB/&gt; [more groups]  
  *writes:* `_gates.csv`

**`AV_82_check_wsp.py`** – Independent check of the AV_81 workspace with FlowKit: read the workspace, apply the gates to the FCS files, compare event counts per gate with the gates.csv. Usage: python AV_82_check_wsp.py &lt;WSP&gt;  
  *reads:* `_gates.csv`

**`AV_83_check_wsp.R`** – Third check of the AV_81 workspace with CytoML/flowWorkspace: gate counts per sample against the gates.csv. Differences of single events at gate borders are expected (FlowKit and CytoML interpolate the transformation differently): tolerance 0.1 % per gate.  
  *reads:* `_gates.csv`

**`AV_84_unmix_run_defl.R`** – Unmix one NK/T run with AutoSpectral: spectra file as argument, autofluorescence (AF) library per sample, deflation of the AF library against one or more markers (argument 5, e.g. TCRgd,Lineage,c-kit), optionally an AF library learned with other spectra (argument 6). Usage: Rscript AV_84_unmix_run_defl.R &lt;spectra file&gt; &lt;name&gt; &lt;raw folder&gt; &lt;output folder&gt; &lt;deflation markers&gt; [spectra for the AF library] Stained samples: AF library (get.af.spectra, som.dim 10, refine) from the COMPLETE paired unstained sample (E/D well &lt;-&gt; F well of the same column), deflation, unmix.autospectral.rcpp(joint, cell.weight = TRUE, noise.floor 125). Unstained samples: only half B (odd events), with an AF library learned on half A (even events). Output: &lt;output folder&gt;/FCS/&lt;name&gt;/&lt;file without " Raw"&gt;.fcs, FCS_ungefaerbt_B/&lt;name&gt;/..., AF/&lt;name&gt;/&lt;well&gt;_af.csv, AV_84_&lt;name&gt;.log  
  *writes:* `_af.csv`

**`AV_87_mix_run.py`** – Version V7MIX: the channels listed in config/nkt_channel_rules.yml (v7mix_without_af) are replaced by cell-wise weighted least squares without AF (V7 spectra), all other channels come from V7_187_DT3 (AV_84, AutoSpectral with AF). Cell-wise WLS: global WLS with weight 1/max(|column mean|,125) over the whole matrix, then per cell 1/max(|fitted value|,125). Unstained samples: half B (events 1,3,5,... as AV_84). Usage: python AV_87_mix_run.py &lt;raw folder&gt; &lt;unmixed folder&gt;          -&gt; &lt;unmixed&gt;/FCS/V7MIX/, &lt;unmixed&gt;/FCS_ungefaerbt_B/V7MIX/  
  *reference inputs:* `NKT_SPECTRA_DIR`  
  *reads:* `*Raw.fcs`

**`AV_92_channel_choice_final.py`** – Version FINAL: per marker the channel of G2P2_187_DT or of V7MIX (fixed rule in config/nkt_channel_rules.yml, determined on separate learning donors) Usage: python AV_92_channel_choice_final.py fap &lt;unmixed folder&gt;  -&gt; &lt;folder&gt;/FCS/FINAL and FCS_ungefaerbt_B/FINAL Values are copied column by column (same events, same order; FSC-A is checked).

**`run_nkt_unmixing.sh`** – NK/T panel: unmixing of one run; same chain for all runs: 1. V7_187_DT3  : AutoSpectral (joint, AF per cell) with V7 spectra, AF library learned with G2P2, deflation TCRgd/Lineage/c-kit       (AV_84) 2. V7MIX       : single channels replaced by cell-wise WLS without AF (config/nkt_channel_rules.yml)                                  (AV_87) 3. G2P2_187_DT : AutoSpectral with G2P2 spectra, deflation TCRgd (version used for gating)                                           (AV_84) 4. FINAL       : per marker the channel of G2P2_187_DT or V7MIX (config/nkt_channel_rules.yml)                                       (AV_92) 5. FINAL_K     : residual-spillover correction FINAL x (I+K)^-1 with config/nkt_residual_spillover_K.json                            (QN_03, check QN_R03) For each version FlowJo copies (AV_75) and an independent check (AV_76). Then: run_nkt_workspace.sh. Usage: bash run_nkt_unmixing.sh &lt;run number&gt;      (environment: config/paths.example.env)

**`run_nkt_workspace.sh`** – NK/T panel: FlowJo workspace with automatic pre-gating (cells -&gt; singlets -&gt; CD45+ leukocytes -&gt; live -&gt; lymphocytes) on the gating version G2P2_187_DT of all runs (AV_81); check of the gate counts with FlowKit (AV_82) and CytoML (AV_83). The gates are then checked and adjusted by hand in FlowJo (manual step, docs/PIPELINE.md). Usage: bash run_nkt_workspace.sh &lt;output.wsp&gt; &lt;run&gt; [&lt;run&gt; ...]

## Residual spillover tool (`00_unmixing/qc_tool/`)

**`QN_01_build_page.py`** – Build the interactive page (HTML) for residual-spillover adjustment of unmixed data. Idea: adjust residual spillover between unmixed channels by a matrix K: X_new = X (I + K)^-1, K[source, target] = k. Equivalent on the level of spectra: S_new = (I + K) S. Data: per stained sample up to --n CD45+ cells (CD45 &gt; 99.5th percentile of the paired unstained sample), lymphocyte flag (SSC below the valley), per sample up to --nu unstained events in the scatter window (central 95 % FSC/SSC of the lymphocytes), linear values as Float32. Usage: python QN_01_build_page.py --gefaerbt &lt;FCS folder&gt; --ungefaerbt &lt;FCS folder&gt; --lauf "&lt;name&gt;" --fassung &lt;name&gt; --aus &lt;page.html&gt; [--n 4000] [--nu 1500] [--start &lt;JSON export of an earlier round&gt;] [--panel NK]  
  *reference inputs:* `NKT_SPECTRA_DIR`, `NKT_TEMPLATE_FCS`, `NKT_THRESHOLDS`  
  *reads:* `CL_01_cluster.csv`, `F* Raw.fcs`, `QN_page_template.html`, `Run*_E*.npy`, `Run<…>_<…>.npy`, `Run_<…>_*_gefärbt__<…> *.npy`

**`QN_03_apply_K.py`** – Apply the final residual-spillover matrix K to FCS files: X_new[:, markers+AF] = X[:, markers+AF] (I + K)^-1; all other columns (scatter, TIME, AF Index) unchanged; same events and order. Usage: python QN_03_apply_K.py &lt;K.json&gt; &lt;source folder FINAL&gt; &lt;target folder FINAL_K&gt;

**`QN_page_template.html`** – page template of the interactive tool (no data; filled by the page builder). User interface in German.

**`QX_page_template.html`** – page template of the interactive tool (no data; filled by the page builder). User interface in German.

## Gates and artefact clusters (`01_gating_artefacts/`)

**`CL_01_artefact_clusters.py`** – Artefact clusters over all NK/T runs: events in the manual gate (lymphocytes), version FINAL. k-means (k = 60, n_init = 4, fixed seed) on a balanced sample (up to 1500 cells per sample); features: asinh(x/6000) of all 33 markers and AF, log10 FSC-A/SSC-A, z-standardised. Per cluster (medians of the events): CD45 and AF relative to the T-cell median of the same sample, share of cells with &gt;= 3 markers &lt; -1 (asinh). Artefact if  neg3 &gt;= 20 %  OR  (CD45 &lt; 0.35 x T  AND  AF &gt; 3 x T)  OR  CD45 &lt; 0.2 x T. Then EVERY event in the manual gate is assigned to the nearest centre -&gt; CL_01_mitglied/Run&lt;r&gt;_&lt;well&gt;.npy (event, cluster, artefact); centres and scaling as CSV for R.  
  *stages:* `nkt_artefacts`, `nkt_gating`  
  *reference inputs:* `NKT_SPECTRA_DIR`  
  *reads:* `GS_01_zahlen.csv`  
  *writes:* `CL_01_cluster.csv`, `CL_01_je_probe.csv`, `CL_01_skalierung.csv`, `CL_01_zentren_roh.csv`

**`CL_03_exclusion_plot.py`** – Visual check of the excluded artefact clusters: one image per run, per sample CD45 x SSC and FSC x SSC of the events in the manual gate, grey = kept, red = CD45 &lt; 0.2 x T, blue = neg3 / CD45 low and AF high. Output CL_03_bilder/Run&lt;r&gt;.png  
  *stages:* `nkt_artefacts`  
  *reads:* `CL_01_cluster.csv`, `Run<…>_E*.npy`  
  *writes:* `Run<…>.png`

**`GS_01_read_gates.py`** – Read the manual gating (FlowJo) with FlowKit: event counts per gate and membership of every event in the last gate (lymphocytes) per sample. Usage: python GS_01_read_gates.py &lt;WSP&gt; [&lt;WSP&gt; ...]  -&gt; GS_01_zahlen.csv, GS_01_mitglied/&lt;group&gt;__&lt;file&gt;.npy (bool per event, last gate)  
  *stages:* `nkt_gating`  
  *writes:* `GS_01_zahlen.csv`

**`run_gating_artefacts.sh`** – NK/T: read the manual gates from the FlowJo workspaces (FlowKit, R check with CytoML) and determine artefact clusters. Usage: bash run_gating_artefacts.sh &lt;workspace.wsp&gt; [&lt;workspace.wsp&gt; ...]   (workspaces checked by hand, see docs/PIPELINE.md)

## NK/T: clustering and populations (`02_nkt_analysis/a_clustering_populations/`)

**`AN_01_flowsom.py`** – Cell selection and first clustering of the NK/T panel: version FINAL_K, manual gate (FlowJo, read by GS_01), without artefact clusters (CL_01), Lin- only (asinh(Lineage/6000) &lt;= 1). FlowSOM (Python), 10x10, 25 metaclusters, seed 20261021, trained on a balanced sample (&lt;= 2000 cells per sample), then all cells assigned. Features: 29 markers (without Lineage, Viability, CD45, NKp80), asinh(x/6000), z-standardised.  
  *stages:* `nkt_analysis`, `nkt_artefacts`, `nkt_gating`  
  *reference inputs:* `NKT_SPECTRA_DIR`, `NKT_THRESHOLDS`  
  *reads:* `GS_01_zahlen.csv`  
  *writes:* `AN_01_anzahl_je_probe.csv`, `AN_01_metacluster_median.csv`, `AN_01_metacluster_pos_pct.csv`, `AN_01_proben.csv`, `AN_01_skalierung.csv`

**`AN_01b_foxp3_check.py`** – Find samples with the FOXP3 staining artefact: share of FOXP3+ among CD3+ analysis cells per sample, robust z over all samples; artefact = FOXP3+ &gt; 50 % of T cells AND CXCR5+ or CD223+ &gt; 5 x median ("all-positive" pattern; a high FOXP3 share alone with normal CXCR5/CD223 is not an artefact). Transfer the result to foxp3_artefact_samples in the local cohort file. Output: AN_01b_foxp3_je_probe.csv, AN_01b_foxp3_proben.txt (list for AN_24, SP_09, SP_11). R check: AN_R01b_foxp3.R  
  *stages:* `nkt_analysis`  
  *reference inputs:* `NKT_THRESHOLDS`  
  *reads:* `AN_01_proben.csv`  
  *writes:* `AN_01b_foxp3_je_probe.csv`, `AN_01b_foxp3_proben.txt`

**`AN_02_flowsom_two_step.py`** – Two-level clustering: FINAL_K, manual gate, without artefact clusters, Lin- (as AN_01); samples with &gt;= 300 evaluable cells; level T = CD3+ (asinh &gt; threshold), level N = CD3- (NK/ILC/other). Features without Lineage, Viability, CD45, NKp80 (unreliable channel), FOXP3, CXCR5, CD223, granzyme B (affected by the FOXP3 artefact) and CD3 (defines the level). FlowSOM 10x10, metaclusters T 20 / N 15, seed 20261021, balanced training (T &lt;= 1500, N &lt;= 600 cells per sample), z-standardised; all cells assigned.  
  *stages:* `nkt_analysis`  
  *reference inputs:* `NKT_SPECTRA_DIR`, `NKT_THRESHOLDS`  
  *reads:* `AN_01_proben.csv`  
  *writes:* `AN_02_anzahl_je_probe.csv`, `AN_02_metacluster_median.csv`, `AN_02_metacluster_pos_pct.csv`, `AN_02_proben.csv`, `AN_02_skalierung_<…>.csv`, `AN_02_zuordnung.csv.gz`

**`AN_03_metacluster_ward.py`** – Metaclusters: FlowSOM nodes of AN_02 are kept and merged by Ward linkage (scipy) of the node medians of the features (z-standardised over cells), because the consensus metaclusters of AN_02 can mix CD4 and CD8 nodes. Output: AN_03_zuordnung.csv.gz (sample, event, level, node, meta), phenotype tables; k per level as argument (default T 24, N 16).  
  *stages:* `nkt_analysis`  
  *reference inputs:* `NKT_SPECTRA_DIR`, `NKT_THRESHOLDS`  
  *reads:* `AN_02_proben.csv`, `AN_02_skalierung_<…>.csv`, `AN_02_zuordnung.csv.gz`  
  *writes:* `AN_03_anzahl_je_probe.csv`, `AN_03_metacluster_median.csv`, `AN_03_metacluster_pos_pct.csv`, `AN_03_zuordnung.csv.gz`

**`AN_04_ad0_ad1.py`** – Normal (Ad0) vs adenoma (Ad1), paired per donor: share of each metacluster (AN_03) within its level (T: % of CD3+, N: % of CD3- Lin-). Pairs: same run and donor, both samples &gt;= 300 cells; tissue corrections are applied in AN_01. Clusters with &gt;= 50 % of cells from one sample are not tested. Wilcoxon signed-rank test (two-sided), Benjamini-Hochberg per level.  
  *stages:* `nkt_analysis`  
  *reads:* `AN_02_proben.csv`, `AN_03_anzahl_je_probe.csv`, `AN_03_metacluster_pos_pct.csv`  
  *writes:* `AN_04_ad0_ad1_cluster.csv`, `AN_04_anteile_je_probe.csv`, `AN_04_paare.csv`

**`AN_05_gated_populations.py`** – Populations without clustering, by fixed thresholds (asinh/6000): same cells as AN_01/02 (manual gate, without artefact clusters, Lin-, &gt;= 300 cells); T = CD3+, N = CD3-. Percentages per sample; normal vs adenoma paired (pairs of AN_04), Wilcoxon and BH. Second implementation in R: AN_R05.  
  *stages:* `nkt_analysis`, `nkt_artefacts`, `nkt_gating`  
  *reference inputs:* `NKT_THRESHOLDS`  
  *reads:* `AN_02_proben.csv`, `AN_04_paare.csv`, `GS_01_zahlen.csv`, `Run<…>_<…>.npy`  
  *writes:* `AN_05_ad0_ad1_populationen.csv`, `AN_05_populationen_je_probe.csv`

**`AN_08_sublineages_reference_style.py`** – Cell-wise sublineages, heat maps and UMAP of the NK/T panel Main T lineage ("container") per FlowSOM node = most frequent cell category of the node (AN_02/03); sublineages cell-wise by fixed thresholds in a fixed order: CD4: Treg (FOXP3+ CD127-; only samples without FOXP3 artefact) -&gt; CD69+ CD103+ = Trm CD103+ -&gt; CD45RA+ CD45RO- -&gt; rest memory; CD8: CD69+ CD103+ = Trm -&gt; CD45RA+ CD45RO- -&gt; CD69+ CD103- -&gt; CD69-; DN: TCRgd+ -&gt; gd T, else IEL-like T; CD3-: NK (CD56+ CD94+ TCRgd- CD4-), ILC (CD127+ CD94- CD4- CD3-): ILC2 CRTH2+, ILC3 NKp44+, rest NKp44-; all other CD3- cells unassigned. Fine clusters = Ward metaclusters (T01-T24, N01-N16); label = sublineage of most cells (plus a second one if &gt;= 20 %). Heat map: z-score of the cluster medians per marker (across rows), markers hierarchically ordered; left: cell number (log10), lineage and cluster strips. UMAP of a balanced sample of cells. Cluster colours = shades of the lineage colour.  
  *stages:* `nkt_analysis`  
  *reference inputs:* `NKT_SPECTRA_DIR`, `NKT_THRESHOLDS`  
  *reads:* `AN_02_proben.csv`, `AN_03_zuordnung.csv.gz`  
  *writes:* `AN_08_cluster_zuordnung.csv`, `AN_08_heatmap_sublinien_werte.csv`, `AN_08_heatmap_werte.csv`, `AN_08_schwellen_ungefaerbt.csv`, `AN_08_umap_punkte.csv.gz`, `AN_08_zellen_sublinie.csv.gz`

**`AN_11_ilc_cd127.py`** – ILC defined by CD127 (c-kit is not used). ILC = CD3- Lin- CD127+ CD94- CD4-; ILC2 = CRTH2+; ILC3 NKp44+ = CRTH2- NKp44+; rest = CRTH2- NKp44- (ILC1 and NKp44- ILC3 cannot be separated). Thresholds per sample and version: 99.5 % of the paired unstained sample (scatter window) for CD127, CD94, CD4, CRTH2, NKp44, CD3; Lin- asinh &lt;= 1. Denominator: all Lin- lymphocytes. Versions: FINAL_K and, as sensitivity, V7_187_DT3 and G2P2_187_DT. Paired tests (pairs of AN_04), Wilcoxon, BH per version.  
  *stages:* `nkt_analysis`, `nkt_artefacts`, `nkt_gating`  
  *reference inputs:* `NKT_THRESHOLDS`  
  *reads:* `AN_02_proben.csv`, `AN_04_paare.csv`, `GS_01_zahlen.csv`, `Run<…>_<…>.npy`  
  *writes:* `AN_11_ilc_ad0_ad1.csv`, `AN_11_ilc_je_probe.csv`

**`AN_12_cd3neg_subclusters.py`** – CD3− compartment, descriptive: at most 800 cells per sample, FlowSOM 8 × 8 on 19 NK/ILC markers, 14 Ward subclusters, UMAP coloured by marker. No test. UMAP coordinates of an existing output are reused.  
  *stages:* `nkt_analysis`, `nkt_artefacts`, `nkt_gating`  
  *reference inputs:* `NKT_THRESHOLDS`  
  *reads:* `AN_02_proben.csv`, `CL_01_mitglied/<…>.npy`, `GS_01_mitglied/<…>.npy`, `GS_01_zahlen.csv`, unmixed FCS files  
  *writes:* `AN_12_lin_cd3neg_zellen.csv.gz`, `AN_12_subcluster_profil.csv`, `UMAP_CD3neg_subclusters.*`

**`AN_14_abundance.py`** – Abundance per sublineage: share of all Lin- lymphocytes per sample (sublineages of AN_08), adenoma vs normal paired (pairs of AN_04), Wilcoxon, BH over all sublineages; figure with paired lines per sublineage.  
  *stages:* `nkt_analysis`  
  *reads:* `AN_04_paare.csv`, `AN_08_zellen_sublinie.csv.gz`  
  *writes:* `AN_14_abundanz_ad0_ad1.csv`, `AN_14_abundanz_je_probe.csv`

**`AN_15_expression.py`** – Marker expression per sublineage, normal vs adenoma: readout = median arcsinh per sample and sublineage (&gt;= 30 cells); z-score over samples Sublineages of AN_08; all markers except Lineage, Viability, NKp80, CD45; FOXP3/CXCR5/CD223/granzyme B only in samples without FOXP3 artefact. Paired Wilcoxon test (pairs with &gt;= 30 cells in both samples); BH over all tests. Figures: effect heat map (median delta z), exhaustion markers paired.  
  *stages:* `nkt_analysis`  
  *reference inputs:* `NKT_SPECTRA_DIR`  
  *reads:* `AN_02_proben.csv`, `AN_04_paare.csv`, `AN_08_zellen_sublinie.csv.gz`  
  *writes:* `AN_15_expression_ad0_ad1.csv`, `AN_15_kennwerte_je_probe.csv`

**`AN_24_ie_trm_sex.py`** – Intraepithelial-like CD8 Trm (IE-TRM), with sex as descriptor IE-TRM = sublineage CD8 Trm (AN_08: CD8 lineage, CD69+ CD103+) AND CD94+ AND CD39+ AND CD103-high. Thresholds per run and marker from a two-component Gaussian mixture (asinh(x/6000), all CD8 Trm cells of the run, fixed seed) = point of equal posterior between the two means; CD103-high = upper component within the (already CD103+) CD8 Trm. Thresholds are determined without sex; sex is joined afterwards. Sex per donor: local pseudonymised sources (config/clinical_sources.yml), only donor code and sex; several sources are compared; 1 = m, 0 = f. Samples with &gt;= 300 analysis cells and &gt;= 30 CD8 Trm. Tests: f vs m (Mann-Whitney, two-sided) per tissue, donor mean and difference; adenoma vs normal paired (Wilcoxon). Sensitivity without samples with FOXP3 artefact. R check: AN_R24_ie_trm_sex.R  
  *stages:* `nkt_analysis`  
  *reads:* `AN_01_proben.csv`, `AN_01b_foxp3_proben.txt`, `AN_04_paare.csv`, `AN_08_zellen_sublinie.csv.gz`  
  *writes:* `AN_24_geschlecht_je_spender.csv`, `AN_24_gmm_schwellen.csv`, `AN_24_ie_trm_geschlecht.png`, `AN_24_je_probe.csv`, `AN_24_tests.csv`

**`run_nkt_analysis.sh`** – NK/T: cell selection, clustering, populations, sublineages, ILC, expression, IE-TRM (Python primary, R independent check).

## NK/T: B-like cells and follicle flag (`02_nkt_analysis/b_bcells_follicle/`)

**`NB_01_b_cells_per_sample.py`** – B-like cells, other Lin+ cells and Tfh-like CD4 cells per sample (version FINAL_K, cell selection as AN_05). Output NB_01_je_probe.csv.  
  *stages:* `nkt_analysis`, `nkt_artefacts`, `nkt_bcells`, `nkt_gating`  
  *reference inputs:* `NKT_SPECTRA_DIR`, `NKT_THRESHOLDS`  
  *reads:* `AN_01b_foxp3_proben.txt`, `AN_02_proben.csv`, `GS_01_zahlen.csv`, `Run<…>_<…>.npy`  
  *writes:* `NB_01_je_probe.csv`

**`NB_02_follicle_spigelman.py`** – Follicle signature, follicle flag, relation to tissue and Spigelman parameters, key readouts with denominator L3 and without follicle-suspect samples.  
  *stages:* `nkt_analysis`, `nkt_bcells`, `nkt_spigelman`  
  *reads:* `AN_04_paare.csv`, `AN_05_populationen_je_probe.csv`, `AN_11_ilc_je_probe.csv`, `AN_14_abundanz_je_probe.csv`, `AN_24_je_probe.csv`, `NB_01_je_probe.csv`, `SP_01_klinik_je_spender.csv`  
  *writes:* `NB_02_01_follikel_signatur.png`, `NB_02_02_ie_trm_follikel.png`, `NB_02_F1_mediane.csv`, `NB_02_F1_signatur.csv`, `NB_02_F2_gewebe_spigelman.csv`, `NB_02_follikel_verdacht_anzahl.csv`, `NB_02_kennzahlen_je_probe.csv`, `NB_02_neubewertung.csv`, `NB_02_neubewertung_lang.csv`

**`run_nkt_bcells.sh`** – NK/T: B-like cells per sample (denominator L3) and follicle flag. NB_02 needs the clinical table of SP_01 (run 03_nkt_spigelman first).

## NK/T: final analysis (`02_nkt_analysis/c_final/`)

**`NF_01_readouts_ad0_ad1.py`** – NK/T final: readouts per sample (denominator L3 = Lin- plus B-like cells) and adenoma vs normal (paired), families F1-F5, with sensitivity analysis. Inputs (read only): stage nkt_analysis (AN_02/04/05/11/14/24), stage nkt_bcells (NB_01). Outputs: NF_01_je_probe.csv, NF_01_ad0_ad1.csv, NF_bootstrap_U.csv. NF_01_je_probe.csv contains donor codes (internal).  
  *stages:* `nkt_analysis`, `nkt_bcells`, `nkt_final`  
  *reads:* `AN_02_proben.csv`, `AN_04_paare.csv`, `AN_05_populationen_je_probe.csv`, `AN_11_ilc_je_probe.csv`, `AN_14_abundanz_je_probe.csv`, `AN_24_je_probe.csv`, `NB_01_je_probe.csv`  
  *writes:* `NF_01_ad0_ad1.csv`, `NF_01_je_probe.csv`, `NF_01_kennwerte_familien.csv`, `NF_bootstrap_U.csv`

**`NF_02_spigelman_L3.py`** – NK/T final: Spigelman parameters x % of lymphocytes (denominator L3). Tests as SP_01. Main sample set and a variant without follicle-suspect samples (difference: without patients with one suspect sample). Outputs: NF_02_spigelman_L3.csv, NF_02_werte_je_spender.csv (internal).  
  *stages:* `nkt_final`, `nkt_spigelman`  
  *reads:* `NF_01_je_probe.csv`, `NF_01_kennwerte_familien.csv`, `SP_01_klinik_je_spender.csv`  
  *writes:* `NF_02_spigelman_L3.csv`, `NF_02_werte_je_spender.csv`

**`NF_02b_nkmarker_spigelman_L3.py`** – NK/T final: part C of SP_09 (NK markers on IE-TRM / non-IE / all CD8 Trm x Spigelman) with denominator L3. Otherwise identical to SP_09 (tests, BH per tissue x parameter x denominator). Self-check: rows "% der Population" must reproduce SP_09_C exactly. Additional variant without follicle-suspect samples. Outputs: NF_02b_C_spigelman.csv, NF_02b_C_werte_je_spender.csv.  
  *stages:* `nkt_final`, `nkt_spigelman`, `nkt_spigelman_input`  
  *reads:* `AN_24_je_probe.csv`, `NF_01_je_probe.csv`, `SP_01_klinik_je_spender.csv`, `SP_09_C_spigelman.csv`, `SP_09_je_probe.csv`  
  *writes:* `NF_02b_C_spigelman.csv`, `NF_02b_C_werte_je_spender.csv`

**`NF_03_figures.py`** – NK/T final: figures and table 1 (display of stored results). Cohort numbers are taken from the data; panels that show single readouts are selected in the local decision file figure_panels.yml; follicle-suspect samples (B-like &gt;= 5 % of L3) are open orange triangles; % of lymphocytes = L3 (NF_02/NF_02b). No donor codes in figures.  
  *stages:* `nkt_bcells`, `nkt_final`, `nkt_spigelman`, `nkt_spigelman_input`  
  *reads:* `AN_04_paare.csv`, `AN_15_kennwerte_je_probe.csv`, `NB_02_kennzahlen_je_probe.csv`, `NF_01_ad0_ad1.csv`, `NF_01_je_probe.csv`, `NF_02_spigelman_L3.csv`, `NF_02_werte_je_spender.csv`, `NF_02b_C_spigelman.csv`, `NF_02b_C_werte_je_spender.csv`, `SP_01_alle_tests.csv`, `SP_01_klinik_je_spender.csv`, `SP_01_sensitivitaet_P1.csv`, `SP_09_A_ie_vs_nichtie.csv`, `SP_09_B_adenom_vs_normal.csv`, `SP_09_je_probe.csv`  
  *writes:* `Fig1D_zusammensetzung.csv`, `Fig3C_forest_werte.csv`, `Fig3D_sensitivitaet.csv`, `FigS1C_kalibrierung.csv`, `FigS5_signatur.csv`, `NF_03_titelwerte.csv`, `Tabelle1_Kohorte.csv`

**`NF_05_ar_er_sex.py`** – AR/ER data check (descriptive): androgen and estrogen receptor per sample in FINAL (without K) and FINAL_K, T cells and CD3- Lin- cells; by sex. Cell selection as NB_01/AN_05 (manual gate, without artefact clusters, Lin-). Positivity threshold per sample and version: 99.5th percentile of the paired unstained sample (half B, scatter window 2.5-97.5 % of the stained sample) as AN_08. Output NF_05_je_probe.csv, NF_05_geschlecht.csv.  
  *stages:* `nkt_analysis`, `nkt_artefacts`, `nkt_final`, `nkt_gating`  
  *reference inputs:* `NKT_THRESHOLDS`  
  *reads:* `AN_02_proben.csv`, `AN_24_je_probe.csv`, `GS_01_zahlen.csv`, `Run<…>_<…>.npy`  
  *writes:* `NF_05_geschlecht.csv`, `NF_05_je_probe.csv`

**`NF_06_b_like_cd4.py`** – Composition of "B-like" cells (Lin+ HLA-DR+ CD3-). The lineage cocktail contains B-cell, myeloid and progenitor markers but no CD3, so that these cells can include B cells, monocytes and dendritic cells. Descriptive: share of CD4+ among B-like cells per sample.  
  *stages:* `nkt_analysis`, `nkt_artefacts`, `nkt_final`, `nkt_gating`  
  *reference inputs:* `NKT_THRESHOLDS`  
  *reads:* `AN_02_proben.csv`, `GS_01_zahlen.csv`, `NF_01_je_probe.csv`, `Run<…>_<…>.npy`  
  *writes:* `NF_06_b_aehnlich_cd4.csv`

**`NF_07_ranked_results.py`** – NK/T: ranked results (adenoma vs normal, then Spigelman; by q) and a workbook with all values for Prism. Display of stored results (NF_01/02/02b, SP_01/09/11/14) and overview figures. Newly calculated: each Spigelman association with q &lt; 0.05 without follicle-suspect samples (same test). Neutral codes instead of donor codes.  
  *stages:* `nkt_analysis`, `nkt_final`, `nkt_spigelman`, `nkt_spigelman_input`  
  *reads:* `AN_04_paare.csv`, `NF_01_ad0_ad1.csv`, `NF_01_je_probe.csv`, `NF_02b_C_werte_je_spender.csv`, `SP_01_klinik_je_spender.csv`, `SP_09_je_probe.csv`  
  *writes:* `Fig1D_zusammensetzung.csv`, `NF_07_adn_rangliste.csv`, `NF_07_spigelman_signifikant.csv`

**`nkt_spigelman_hits.py`** – Collect all NK/T Spigelman associations with q &lt; 0.05 together with the values per patient (used by NF_07 and ADD_03). Not collected: SP_01 tests of gated populations and of fractions with denominators other than L3; they are listed in table B of ES_03.  
  *reads:* `AN_03_metacluster_pos_pct.csv`, `AN_04_anteile_je_probe.csv`, `NF_02_spigelman_L3.csv`, `NF_02b_C_spigelman.csv`, `NF_02b_C_werte_je_spender.csv`, `SP_01_alle_tests.csv`, `SP_11_Z4_spigelman.csv`, `SP_11_Z4_werte_je_spender.csv`, `SP_14_C_spigelman.csv`, `SP_14_C_werte_je_spender.csv`

**`run_nkt_final.sh`** – NK/T final analysis: readouts per sample, adenoma vs normal, Spigelman with denominator L3, figures; then the R checks.

## NK/T x Spigelman (`03_nkt_spigelman/`)

**`SP_00_input_exclusions.py`** – Inputs of the Spigelman stage without excluded patients (excluded_donors in the local cohort file). Files of stage nkt_analysis stay unchanged. Rows of excluded samples are removed; AN_04_paare: pairs with an excluded sample are removed; other files are linked.  
  *stages:* `nkt_analysis`, `nkt_spigelman`, `nkt_spigelman_input`  
  *reads:* `AN_02_proben.csv`  
  *writes:* `AN_04_paare.csv`, `SP_00_excluded_samples.csv`

**`SP_01_spigelman_association.py`** – Spigelman parameters x NK/T endpoints (exploratory). Inputs from SP_00 (stage nkt_spigelman_input). Clinical table: FAP_REF_CLINICAL_XLSX (sheet Spigelman, header in row 2; config/clinical_spigelman_columns.txt). Parameters P1-P7 per patient; tissue normal / adenoma / difference adenoma - normal; Spearman (asymptotic, n &gt;= 10) or Mann-Whitney (asymptotic, continuity correction, &gt;= 5 per group). BH per area x tissue x parameter; main family P1 in normal mucosa; sensitivity S3 for P1 (without imputed records).  
  *stages:* `nkt_spigelman`, `nkt_spigelman_input`  
  *reference inputs:* `CLINICAL_XLSX`  
  *reads:* `AN_02_proben.csv`, `AN_04_ad0_ad1_cluster.csv`, `AN_04_anteile_je_probe.csv`, `AN_05_populationen_je_probe.csv`, `AN_11_ilc_je_probe.csv`, `AN_14_abundanz_je_probe.csv`, `AN_15_kennwerte_je_probe.csv`, `AN_24_geschlecht_je_spender.csv`, `AN_24_je_probe.csv`  
  *writes:* `SP_01_alle_tests.csv`, `SP_01_beschreibend.csv`, `SP_01_klinik_je_spender.csv`, `SP_01_sensitivitaet_P1.csv`, `SP_01_uebersicht.csv`

**`SP_09_nk_marker_trm.py`** – NK-cell markers on CD8 Trm (IE-TRM, non-IE, all) and reference populations. Inputs from SP_00 (stage nkt_spigelman_input). Positive = asinh(x/6000) &gt; 99.5th percentile of the paired unstained sample in the scatter window (as AN_08). IE-TRM with the mixture thresholds of AN_24. Analyses A (IE vs non-IE), B (adenoma vs normal), C (Spigelman P1-P7).  
  *stages:* `nkt_spigelman`, `nkt_spigelman_input`  
  *reads:* `AN_01b_foxp3_proben.txt`, `AN_02_proben.csv`, `AN_04_paare.csv`, `AN_08_zellen_sublinie.csv.gz`, `AN_24_gmm_schwellen.csv`, `AN_24_je_probe.csv`, `SP_01_klinik_je_spender.csv`  
  *writes:* `SP_09_A_ie_vs_nichtie.csv`, `SP_09_B_adenom_vs_normal.csv`, `SP_09_C_spigelman.csv`, `SP_09_C_werte_je_spender.csv`, `SP_09_beschreibung.csv`, `SP_09_ie_abgleich_AN24.csv`, `SP_09_je_probe.csv`, `SP_09_schwellen_ungefaerbt.csv`

**`SP_11_expression_zscore.py`** – Expression of all markers as z-score: IE-TRM, non-IE CD8 Trm and all sublineages of AN_15. Inputs from SP_00 (stage nkt_spigelman_input). Readout = median asinh(x/6000) per sample and population (&gt;= 30 cells), as AN_15. Tests/BH only over the functional markers (FUNK); identity markers (IDENT) are descriptive, q empty. NK score S1-S3. Z1 map, Z2 IE vs non-IE paired, Z3 adenoma vs normal paired, Z4 Spigelman (P1, P5), run diagnostics (Kruskal-Wallis).  
  *stages:* `nkt_spigelman`, `nkt_spigelman_input`  
  *reference inputs:* `NKT_SPECTRA_DIR`  
  *reads:* `AN_01b_foxp3_proben.txt`, `AN_02_proben.csv`, `AN_04_paare.csv`, `AN_08_zellen_sublinie.csv.gz`, `AN_15_kennwerte_je_probe.csv`, `AN_24_gmm_schwellen.csv`, `AN_24_je_probe.csv`, `SP_01_klinik_je_spender.csv`  
  *writes:* `SP_11_S1_nkscore_ie_vs_nichtie.csv`, `SP_11_S2_nkscore_adenom_vs_normal.csv`, `SP_11_S3_nkscore_je_spender.csv`, `SP_11_S3_nkscore_spigelman.csv`, `SP_11_Z1_landkarte.csv`, `SP_11_Z2_ie_vs_nichtie.csv`, `SP_11_Z3_adenom_vs_normal.csv`, `SP_11_Z4_spigelman.csv`, `SP_11_Z4_werte_je_spender.csv`, `SP_11_kennwerte_je_probe.csv`, `SP_11_nk_score_je_probe.csv`, `SP_11_run_hinweis.csv`

**`SP_14_decomposition_cd94.py`** – Decomposition of IE-TRM by CD94 within the CD8 Trm. Mixture thresholds per run from AN_24 (fixed). Groups G1 CD94+ CD39+ CD103high (= IE-TRM), G2 CD94- CD39+ CD103high, G3 other CD94+, G4 other CD94-; sums S_DP, S_94; quotients Q1, Q2.  
  *stages:* `nkt_spigelman`, `nkt_spigelman_input`  
  *reads:* `AN_02_proben.csv`, `AN_04_paare.csv`, `AN_08_zellen_sublinie.csv.gz`, `AN_24_gmm_schwellen.csv`, `AN_24_je_probe.csv`, `SP_01_klinik_je_spender.csv`  
  *writes:* `SP_14_B_adenom_vs_normal.csv`, `SP_14_C_spigelman.csv`, `SP_14_C_werte_je_spender.csv`, `SP_14_beschreibung.csv`, `SP_14_je_probe.csv`

**`run_nkt_spigelman.sh`** – NK/T x Spigelman (exploratory). SP_00 writes the inputs without excluded patients.

## MAC panel: runner (`04_mac/`)

**`run_mac.sh`** – MAC panel. Several steps need manual work in FlowJo or an analyst decision in between (docs/PIPELINE.md), therefore the script is split into sections: bash run_mac.sh &lt;section&gt; [argument]  
  *stages:* `mac_cd45`

## MAC: unmixing (`04_mac/a_unmixing/`)

**`ME_02_autospectral.R`** – AutoSpectral unmixing of one MAC run with a given set of reference spectra. Usage: Rscript ME_02_autospectral.R &lt;run&gt; &lt;spectra.csv&gt; &lt;name&gt; [wells, e.g. D01,D02]   -&gt; versions &lt;name&gt;_WLS and &lt;name&gt;_AF Used twice: with name V3 (single-stain spectra) as basis of the gating version GATE2 (MB_03), and with name SL to obtain the autofluorescence (AF) library of each sample for the hybrid version (ME_06). &lt;name&gt;_WLS: unmix.wls (noise floor 125), no AF correction. &lt;name&gt;_AF : AF library get.af.spectra (som.dim 10, refine) and unmix.autospectral.rcpp (joint, cell.weight, noise floor 125). Stained samples: AF library from the complete paired unstained sample. Unstained samples: only odd events (half B) are unmixed, with an AF library learned on the even events (half A), so that half B can serve as negative control. Pairing: stained well D&lt;nn&gt; with unstained well F&lt;nn&gt;; stops if donor or tissue code in $CELLS differ.  
  *writes:* `_af.csv`

**`ME_06_ws_hybrid.py`** – Versions WS (instrument unmixing, Sony WLSM, unchanged) and WS_AF (hybrid: u_WS - k (AF_j M_s); k and j from joint_k with the SL spectra). Stained: all events, AF library AF/SL_AF/&lt;D..&gt;_af.csv (ME_02, from the COMPLETE unstained sample). Unstained: half B (odd events = Python 0,2,4...), AF library from half A (ME_06a). Output: MAC_Run_&lt;r&gt;_entmischt/{FCS,FCS_ungefaerbt_B}/{WS,WS_AF}/&lt;name&gt;.fcs (scatter, TIME, 33 markers, AF, AF Index). Usage: python ME_06_ws_hybrid.py &lt;run&gt;. Licence: AGPL-3.0-or-later.  
  *stages:* `mac_unmixing`  
  *reference inputs:* `MAC_SPECTRA_SL`  
  *reads:* `*WLSM.fcs`, `<…> *Raw.fcs`, `<…>_af.csv`, `<…>_af_A.csv`, `WLSM.fcs`

**`ME_06a_af_half_a.R`** – AF library from half A (even events) of the unstained raw files, SL spectra; used only to unmix half B of the unstained samples.  
  *reference inputs:* `MAC_SPECTRA_SL`

**`ME_09_af_choice.py`** – Choice per marker between WS and WS_AF (version WS_F1), determined on one learning run; evaluation on the other runs.  
  *stages:* `mac_cd45`, `mac_unmixing`  
  *reads:* `<…> *.fcs`, `F<…> *.fcs`, `MC_01_ereignisse.parquet`  
  *writes:* `ME_09_af_wahl.csv`, `ME_09_bericht.json`, `ME_09_kennzahlen_learning_run.csv`, `ME_09_kriterien_nutzergate.csv`, `ME_09_kriterien_schwellengate.csv`

**`ME_10_write_ws_f1.py`** – Write version WS_F1 = WS, with the markers chosen in ME_09_af_wahl.csv taken from WS_AF. AF and AF Index from WS_AF. All runs, stained and unstained half B.  
  *stages:* `mac_unmixing`  
  *reads:* `*.fcs`, `ME_09_af_wahl.csv`

**`autospectral_joint.py`** – Python/numpy translation of unmix.autospectral.joint() (AF-only path, R/unmix_autospectral_joint.R) from AutoSpectral 1.8.0, https://github.com/DrCytometer/AutoSpectral, by Oliver Burton, Adrian Liston and Nathan Laniewski, licensed AGPL (&gt;= 3). Modified version, see the file header.

**`mac_functions.py`** – Shared constants and functions of the MAC-panel scripts.  
  *reference inputs:* `MAC_SPECTRA_V3`

## MAC: residual spillover (`04_mac/b_residual_spillover/`)

**`QM_01_build_page.py`** – MAC version of the residual-spillover page (template QX_page_template.html). Data: WS_F1, cells = manual CD45 gate per event (MC_01), lymphocyte flag by the SSC valley, unstained half B in the scatter window. Usage: python QM_01_build_page.py &lt;page.html&gt; [--n 3000] [--nu 800] [--start &lt;export JSON&gt;]  
  *stages:* `mac_cd45`  
  *reference inputs:* `MAC_MARKER_FLUOROCHROME`, `MAC_SPECTRA_V3`  
  *reads:* `<…> *.fcs`, `F<…> *.fcs`, `MC_01_ereignisse.parquet`

**`QM_02_read_export.py`** – Text export of the page -&gt; K as JSON (eintraege quelle/ziel/k = entries source/target/k) and drawn regions (polygons). Text format of the page: "&lt;run&gt; | &lt;target&gt; - &lt;source&gt; | k = &lt;k&gt; | vorher &lt;k0&gt;" (with en dash); K[source, target] = k.

**`QM_03_apply_K.py`** – Apply the residual-spillover matrix K to version WS_F1, all runs, stained and unstained half B. X_new[:, markers] = X[:, markers] (I + K)^-1 with K[source, target] = k; scatter, TIME, AF and AF Index unchanged. Usage: python QM_03_apply_K.py &lt;K.json&gt; &lt;target version, e.g. WS_F1_K1220V&gt;  
  *stages:* `mac_qc`  
  *reference inputs:* `MAC_SPECTRA_V3`  
  *reads:* `*.fcs`  
  *writes:* `QM_03_<…>_angewendet.json`

## MAC: gating files and CD45 events (`04_mac/c_gating/`)

**`MB_01_flowjo_copies.R`** – FlowJo copies of one unmixed version of a MAC run in the channel format of the instrument files (names, descriptions, ranges from a template FCS). Same events in the same order as the raw file, so that gates can be transferred to any unmixed version as event indices. Usage: Rscript MB_01_flowjo_copies.R &lt;run&gt; &lt;version&gt;   -&gt; MAC_Run_&lt;r&gt;_entmischt/FlowJo_&lt;version&gt;/{gefaerbt,ungefaerbt_haelfteB}/  
  *reference inputs:* `MAC_MARKER_FLUOROCHROME`, `MAC_SPECTRA_V3`, `MAC_TEMPLATE_FCS`

**`MB_02_build_wsp.py`** – FlowJo workspace for the manual gating of the MAC panel with pre-drawn gates SSC-A limits reach the top of the scale, so that large cells stay in the gates. No gate on Lineage (lineage-positive cells are handled by clustering). Hierarchy per stained sample: cells (FSC-A x SSC-A) -&gt; singlets (FSC-A x FSC-H) -&gt; CD45+ leukocytes (CD45 x SSC-A) -&gt; live (viability x SSC-A, polygon with a step at the SSC valley) -&gt; leukocytes FSC-SSC (SSC-A to the top) -&gt; lymphocytes (FSC-A x SSC-A; reference for B-cell markers on the spillover page only) No gates on Lineage, CD19, HLA-DR. Unstained samples: cells and singlets only (scatter gates of the paired stained sample). The live threshold above the SSC valley uses the paired unstained sample of the same version, which accounts for the AF shift of viability. Option --bis-cd45 (used in this project): only cells -&gt; singlets -&gt; CD45+ leukocytes; no live, FSC/SSC or lymphocyte gate (dead cells are handled by clustering). Usage: python MB_02_build_wsp.py [--bis-cd45] &lt;WSP&gt; "&lt;group&gt;=&lt;FlowJo folder&gt;" [...]  
  *writes:* `_gates.csv`

**`MB_03_gate2_version.py`** – Version GATE2 (MAC): V3_AF for all channels, viability from V3_WLS. Reason: the CD45 threshold from unstained samples is AF-shifted in V3_WLS; viability separates live and dead cells better in V3_WLS. Same events and order as the raw file. Output per run &lt;unmixed&gt;/FCS/GATE2 and FCS_ungefaerbt_B/GATE2. Check: MB_R03_gate2_check.R  
  *stages:* `mac_base`

**`MC_01_events.py`** – Event set of the MAC panel from the manual CD45 gate. Reads the manual gates from the workspace, applies singlets (FSC-A x FSC-H) and single cells (SSC-A x SSC-H) at the root, flags the complete manual CD45 gate and takes per stained sample all CD45+ events plus up to 20,000 of the other single cells (seed 0, weight N/n). Unstained: same singlet polygons as the paired stained sample -&gt; 99.5th percentile per channel.  
  *writes:* `MC_01_ereignisse.parquet`, `MC_01_schwellen_ungefaerbt_q995.csv`, `MC_01_zaehlung_python.csv`

## MAC: stage 1 (Leiden per run) (`04_mac/d_stage1_clustering/`)

**`MH_01_prepare_flowjo_live.py`** – Files for the manual live/dead gate: FlowJo copies of WS_F1_K1220V (names/channels as FlowJo_GATE2) with the extra channel CD45_Ihr_Gate (manual CD45 gate per event), and a workspace. Option --projected: run that is projected.  
  *stages:* `mac_base`, `mac_cd45`, `mac_stage1_reference`  
  *reference inputs:* `MAC_WSP_CD45`  
  *reads:* `*.fcs`, `<…> *.fcs`, `MC_01_ereignisse.parquet`  
  *writes:* `_kopien.csv`

**`MH_02_read_live.py`** – Read the manual gate "LD" (dead cells) from the workspace and apply it to ALL events of each sample (polygon SSC-A x viability in the transformation of the workspace). Output: LD flag for the events of MK_01, counts per sample, equality of the polygons per run.  
  *stages:* `mac_base`, `mac_stage1_reference`  
  *reference inputs:* `MAC_WSP_LD`  
  *reads:* `MK_01_ereignisse.parquet`  
  *writes:* `MH_02_ld_ereignisse.parquet`, `MH_02_ld_je_probe.csv`

**`MK_01_events_thresholds.py`** – Events of MC_01 (same events, weights and CD45 flag), values from WS_F1_K1220V; positivity thresholds = 99.5th percentile of the unstained half B (singlet polygons of the stained sample); viability threshold per SSC zone (below/above the SSC limit of the sample). Option --projected: events of MP1_01.  
  *stages:* `mac_base`, `mac_cd45`, `mac_projection`  
  *reference inputs:* `MAC_WSP_CD45`  
  *reads:* `<…> *.fcs`, `F<…> *.fcs`, `MC_01_ereignisse.parquet`, `MP1_01_pool.parquet`, `MP1_01_unstained_single_cells.npz`  
  *writes:* `MK_01_ereignisse.parquet`, `MK_01_schwellen.csv`

**`MK_02_cluster.py`** – Leiden clustering per run: arcsinh cofactor max(150; 5 x rSD(neg) / 2) per run and marker, scaling (max 6), PCA 15, 15 neighbours, resolution 1.0, seed 0, igraph implementation, n_iterations -1; 33 fluorescence channels including viability and CD45, without AF and scatter.  
  *reads:* `MK_01_ereignisse.parquet`  
  *writes:* `MK_02_run<…>_kofaktoren.csv`, `MK_02_run<…>_zuordnung.csv.gz`

**`MK_03_classes_groups.py`** – Cluster classes (UNWEIGHTED fractions) and counts per sample (weighted), flags for sample-specific clusters and for the suspicion groups A1-A3/B1-B2. Groups are not excluded automatically; the analyst decides.  
  *stages:* `mac_base`  
  *reads:* `<…> *.fcs`, `MH_02_ld_ereignisse.parquet`, `MK_01_ereignisse.parquet`, `MK_01_schwellen.csv`, `MK_02_run<…>_kofaktoren.csv`, `MK_02_run<…>_zuordnung.csv.gz`, `mac_suspicion_groups.yml`  
  *writes:* `MK_03_cluster.csv`, `MK_03_gruppen_cluster_profil.csv`, `MK_03_je_probe.csv`, `MK_03_run<…>_heatmap.png`, `MK_03_zuordnung.csv.gz`

**`MK_04_suspected_artefacts.py`** – Suspicion patterns V1-V8 per cluster: flags only, no exclusion. Unweighted fractions.  
  *stages:* `mac_base`  
  *reference inputs:* `MAC_SPECTRA_V3`  
  *reads:* `MK_01_ereignisse.parquet`, `MK_01_schwellen.csv`, `MK_02_run<…>_zuordnung.csv.gz`, `MK_03_cluster.csv`  
  *writes:* `MK_04_artefakt_verdacht.csv`

## MAC: stage 2 (subsets) (`04_mac/e_stage2_subsets/`)

**`MS_00_input.py`** – Input of stage 2: leukocytes of stage 1 (MK_03) without the clusters excluded by the analyst (decision file mac_stage1_clusters.yml); arcsinh with the stage-1 cofactors per run, positive = &gt; 99.5th percentile of the unstained sample (MK_01); flag for small events, groups A1-A3/B1/B2, manual gate, weight.  
  *stages:* `mac_stage1_reference`, `mac_stage2_reference`  
  *reads:* `MK_01_ereignisse.parquet`, `MK_01_schwellen.csv`, `MK_02_run<…>_kofaktoren.csv`, `MK_03_zuordnung.csv.gz`, `mac_stage1_clusters.yml`  
  *writes:* `MS_00_eingang.parquet`

**`MS_02_leukocyte_clustering.R`** – Clustering of leukocytes (reference runs): 25 type markers, arcsinh (stage-1 cofactors) -&gt; scaling 1st-99th percentile -&gt; cyCombine (batch = run, no covariate, 8x8, scale, seed 1234) -&gt; FlowSOM 10x10 -&gt; ConsensusClusterPlus, 20 metaclusters. Automatic containers per metacluster are written for orientation; the assignment used is the analyst decision in mac_metaclusters.yml.  
  *stages:* `mac_stage2_reference`  
  *reads:* `MS_00_eingang.parquet`  
  *writes:* `MS_02_cluster.csv.gz`, `MS_02_container.csv`

**`MS_04_profile_heatmap.py`** – Profile of the leukocyte metaclusters (MS_02) without thresholds: median arcsinh (stage-1 cofactors) per cluster and marker; colour = z over the 20 clusters per marker; with n, share of large events (SSC above the limit), FSC/SSC median, AF, share of small events.  
  *stages:* `mac_stage1_reference`, `mac_stage2_reference`  
  *reads:* `MK_01_ereignisse.parquet`, `MK_01_schwellen.csv`, `MS_00_eingang.parquet`, `MS_02_cluster.csv.gz`  
  *writes:* `MS_04_profil_meta20.csv`, `MS_04_profil_meta20.png`

**`MS_05_subcluster.R`** – Sub-clustering of the B and myeloid compartments (FlowSOM 8x8 for B, 6x6 for myeloid; ConsensusClusterPlus, k = 22, seed 1234), compartments from the analyst assignment (MS_00c), uncorrected arcsinh values, scaling 1st-99th percentile. Labels: MS_06.  
  *stages:* `mac_stage2_reference`  
  *reads:* `MS_00c_eingang.parquet`  
  *writes:* `MS_05_fein.csv.gz`

**`MS_05a_container_gmm.py`** – Compartments from the analyst assignment of the metaclusters and two-component Gaussian mixture thresholds per run, compartment and marker with T/NK cells as reference; writes MS_00c_eingang.parquet (pos_* = mixture threshold, columns meta20, gruppe_nutzer, komp) and MS_05a_schwellen.csv.  
  *stages:* `mac_stage2_reference`  
  *reads:* `MS_00_eingang.parquet`, `MS_02_cluster.csv.gz`, `mac_metaclusters.yml`  
  *writes:* `MS_00c_eingang.parquet`, `MS_05a_schwellen.csv`

**`MS_06_labels_umap_heatmap.py`** – Rule-based profile labels per fine cluster (z over the fine clusters of the compartment), main lineages, counts per sample, UMAP (all cells and per compartment) and heat maps.  
  *stages:* `mac_stage1_reference`, `mac_stage2_reference`  
  *reads:* `MK_01_ereignisse.parquet`, `MK_01_schwellen.csv`, `MS_00c_eingang.parquet`, `MS_05_fein.csv.gz`  
  *writes:* `MS_06_01_UMAP_gesamt_hauptlinien.png`, `MS_06_feincluster_labels.csv`, `MS_06_je_probe.csv`, `MS_06_umap_<…>.csv`, `MS_06_umap_gesamt.csv`, `MS_06_zellen.csv.gz`

**`MS_10_final_assignment.py`** – Final assignment of the fine clusters (analyst decision file mac_fine_clusters.yml). It replaces the rule-based labels of MS_06 after comparison of the marker profiles with the literature. Outputs: MS_10_zuordnung_feincluster.csv, MS_10_zellen.csv.gz, MS_10_je_probe.csv, MS_10_gepoolt.csv, MS_10_haeufigkeiten.xlsx, Abbildungen/MS_10_*.png  
  *stages:* `mac_stage2_reference`  
  *reads:* `MS_00c_eingang.parquet`, `MS_06_feincluster_labels.csv`, `MS_06_zellen.csv.gz`, `mac_fine_clusters.yml`  
  *writes:* `MS_10_gepoolt.csv`, `MS_10_haeufigkeiten.xlsx`, `MS_10_je_probe.csv`, `MS_10_zellen.csv.gz`, `MS_10_zuordnung_feincluster.csv`

**`MS_11_pc_cd45neg.py`** – Additional category "plasma cell, CD45-negative (suspected)". Separate report, numbers of MS_10 unchanged. Outputs MS_11_ereignisse.csv.gz, MS_11_je_probe.csv, MS_11_zusammenfassung.csv, MS_11_pc_cd45neg.xlsx, Abbildungen/MS_11_01_*.png  
  *stages:* `mac_projection`, `mac_stage1`, `mac_stage2`  
  *reads:* `MH_02_ld_ereignisse.parquet`, `MK_01_ereignisse.parquet`, `MK_02_run<…>_kofaktoren.csv`, `MK_03_zuordnung.csv.gz`, `MP1_03_decisions.csv`, `MS_00c_eingang.parquet`, `MS_10_zellen.csv.gz`, `mac_stage1_clusters.yml`  
  *writes:* `MS_11_01_pc_cd45neg_vergleich.png`, `MS_11_ereignisse.csv.gz`, `MS_11_je_probe.csv`, `MS_11_pc_cd45neg.xlsx`, `MS_11_zusammenfassung.csv`

**`stage2_tables.py`** – Frequencies per sample and figures of the final stage-2 assignment; used by MS_10 (reference runs) and MP1_06 (with the projected run).  
  *reads:* `MS_06_umap_<…>.csv`, `MS_06_umap_gesamt.csv`  
  *writes:* `MS_10_01_UMAP_gesamt_final.png`, `MS_10_0<…>_Anteile_je_Probe_<…>.png`, `MS_10_0<…>_Heatmap_<…>_final.png`, `MS_10_0<…>_UMAP_<…>_final.png`

## MAC x Spigelman (`04_mac/f_spigelman/`)

**`MSP_01_spigelman_mac.py`** – Spigelman parameters x MAC readouts (exploratory; final assignment MS_10). Method as for the NK/T panel (SP_01).  
  *stages:* `mac_spigelman`, `mac_stage2`, `nkt_analysis`  
  *reference inputs:* `CLINICAL_XLSX`  
  *reads:* `AN_02_proben.csv`, `D* Raw.fcs`, `MS_10_je_probe.csv`, `MS_10_zuordnung_feincluster.csv`, `MS_11_je_probe.csv`  
  *writes:* `MSP_01_alle_tests.csv`, `MSP_01_beschreibend.csv`, `MSP_01_excluded_samples.csv`, `MSP_01_klinik_je_spender.csv`, `MSP_01_proben.csv`, `MSP_01_run_hinweis.csv`, `MSP_01_sensitivitaet.csv`, `MSP_01_spigelman_nach_run.csv`, `MSP_01_werte_je_spender.csv`

**`MSP_02_robustness_figures.py`** – Robustness of the associations (S3, S4, leave-one-run-out), figures, workbook. Inputs MSP_01_*. No donor codes in figures.  
  *stages:* `mac_spigelman`  
  *reads:* `MSP_01_alle_tests.csv`, `MSP_01_klinik_je_spender.csv`, `MSP_01_proben.csv`, `MSP_01_werte_je_spender.csv`  
  *writes:* `MSP_01_beschreibend.csv`, `MSP_01_run_hinweis.csv`, `MSP_01_sensitivitaet.csv`, `MSP_01_spigelman_nach_run.csv`, `MSP_02_Spigelman_MAC_Ergebnisse.xlsx`, `MSP_02_robustheit.csv`

**`MSP_03_run_diagnostics.py`** – Run diagnostics of the Spigelman associations (additional, not pre-specified). The run is NOT regressed out. (a) number of runs with detection, (b) permutation test within runs (|Spearman rho|, 20,000 permutations, seed 20261113).  
  *stages:* `mac_spigelman`  
  *reads:* `MSP_01_klinik_je_spender.csv`, `MSP_01_proben.csv`, `MSP_01_werte_je_spender.csv`, `MSP_02_robustheit.csv`  
  *writes:* `MSP_03_run_diagnose.csv`

**`MSP_03b_figure_excel.py`** – Figure of the associations that fulfil the criteria of the run diagnostics (MSP_03), and workbook sheet with the run diagnostics. No donor codes.  
  *stages:* `mac_spigelman`  
  *reads:* `MSP_01_klinik_je_spender.csv`, `MSP_01_proben.csv`, `MSP_01_werte_je_spender.csv`, `MSP_03_run_diagnose.csv`  
  *writes:* `MSP_02_Spigelman_MAC_Ergebnisse.xlsx`

## MAC: adenoma vs normal (`04_mac/g_adenoma_vs_normal/`)

**`MAN_01_adenom_normal.py`** – MAC: adenoma vs normal, paired (MS_10). Families FA (main lineages, % of leukocytes), FB (ratios), FC (robust subsets, % of leukocytes/compartment/macrophages), FC* (descriptive subsets); variants: main analysis, unweighted, plasma cells including suspected CD45-negative. Outputs: MAN_01_je_probe.csv (internal), MAN_01_adenom_normal.csv, MAN_01_run_dominanz.csv, MAN_bootstrap_U.csv.  
  *stages:* `mac_adenoma`, `mac_spigelman`, `mac_stage2`  
  *reads:* `MSP_01_klinik_je_spender.csv`, `MSP_01_proben.csv`, `MS_10_je_probe.csv`, `MS_10_zellen.csv.gz`, `MS_10_zuordnung_feincluster.csv`, `MS_11_je_probe.csv`  
  *writes:* `MAN_01_adenom_normal.csv`, `MAN_01_je_probe.csv`, `MAN_01_kennwerte_familien.csv`, `MAN_01_paare.csv`, `MAN_01_run_dominanz.csv`, `MAN_bootstrap_U.csv`

## MAC: projected run (`04_mac/h_projected_run/`)

**`MP1_01_events.py`** – Projected MAC run: event pool taken directly from the analyst workspace of this run (FlowKit evaluates the gate hierarchy as drawn). Gates: Singlets &gt; Single Cells &gt; CD45+ Ihr Gate &gt; viable. Dead = single cell outside "viable". For events outside the CD45 gate the same polygon "viable" is applied as a copy directly below Single Cells, so that every event has a live/dead flag. Event pool as in MC_01: all CD45+ events (weight 1) plus a random sample (seed 0, at most 20,000) of the remaining single cells (weight N/n). Unstained half B: Single Cells with the gates of the paired stained sample -&gt; mask for the 99.5 % thresholds (MK_01 --projected). Check: counts per gate against the counts stored by FlowJo in the workspace. Input: FlowJo copies written by MH_01 --projected (MAC_Run_&lt;r&gt;_entmischt/FlowJo_WS_F1_K1220V) and FAP_REF_MAC_WSP_PROJECTED.  
  *stages:* `mac_projection`  
  *reference inputs:* `MAC_WSP_PROJECTED`  
  *writes:* `MP1_01_counts.csv`, `MP1_01_dead_per_sample.csv`, `MP1_01_pool.parquet`, `MP1_01_unstained_single_cells.npz`

**`MP1_02_live_flag.py`** – Projected MAC run: live/dead flag in the event order of MK_01 --projected (same file name and format as MH_02 for the reference runs).  
  *stages:* `mac_projection`  
  *reads:* `MK_01_ereignisse.parquet`, `MP1_01_pool.parquet`  
  *writes:* `MH_02_ld_ereignisse.parquet`

**`MP1_03_cluster_rule.py`** – Projected MAC run: decision on suspicious stage-1 clusters by fixed categories (the categories used by the analyst for the reference runs). K1 aggregate (groups A1/A2/B2, or mean positivity &gt;= 0.35 and FSC &gt;= 2 x lymphocytes)                    -&gt; exclude K3 small HLA-DR+ CD39+ CD68+ events (patterns V1/V2 and FSC &lt; 0.6 x lymphocytes)                         -&gt; keep, flag as small K2 autofluorescence over-subtraction (V4) or group A3                                                    -&gt; keep K4 spectral pattern V2, not small                                                                        -&gt; keep no suspicion pattern                                                                                     -&gt; keep only V6 (sample-specific) and/or V8 (close to the dead-cell criterion), or no category                   -&gt; exclude Patterns V1-V8: MK_04. Output: MP1_03_decisions.csv (column decision: exclude | small | keep).  
  *stages:* `mac_projection`  
  *reads:* `MK_04_artefakt_verdacht.csv`  
  *writes:* `MP1_03_decisions.csv`

**`MP1_04_input.py`** – Projected MAC run: stage-2 input computed exactly as MS_00 (reference runs), and export of the reference cells with their fixed assignments (metacluster, compartment, fine cluster, final labels) for the projection in R (MP1_05).  
  *stages:* `mac_projection`, `mac_stage2_reference`  
  *reads:* `MK_01_ereignisse.parquet`, `MK_01_schwellen.csv`, `MK_02_run<…>_kofaktoren.csv`, `MK_03_zuordnung.csv.gz`, `MP1_03_decisions.csv`, `MS_00c_eingang.parquet`, `MS_05_fein.csv.gz`, `MS_10_zellen.csv.gz`  
  *writes:* `MP1_04_input.csv.gz`, `MP1_04_input.parquet`, `MP1_04_reference.csv.gz`

**`MP1_05_projection.R`** – Projection of one MAC run onto the existing stage-2 solution of the reference runs (reference assignments stay unchanged). Step 1 (metacluster -&gt; compartment): feature space of MS_02 - 25 type markers, arcsinh (stage-1 cofactors), scaling 1st-99th percentile over all cells, cyCombine batch correction (batch = run, 8 x 8, "scale", seed 1234) over reference and new cells; majority vote of the k = 15 nearest reference cells. Step 2 (fine clusters B / myeloid): feature space of MS_05 - compartment markers, uncorrected arcsinh, scaling 1st-99th percentile of the reference cells; majority vote of the k = 15 nearest reference cells. Mode "validate &lt;run&gt;": a reference run is treated as if it were new (reference = remaining runs) and compared with its own labels. Usage: Rscript MP1_05_projection.R [project | validate &lt;run&gt;]  
  *stages:* `mac_projection`  
  *reads:* `MP1_04_input.csv.gz`, `MP1_04_reference.csv.gz`  
  *writes:* `MP1_05_validate_agreement.csv`, `MP1_05_validate_cells.csv.gz`, `MP1_05_validate_fractions.csv`

**`MP1_06_merge.py`** – Add the projected MAC run to the stage-1 and stage-2 tables of the reference runs without changing the reference runs. Output 1 (stage mac_stage1): MK_01/MK_03/MK_04/MH_02 tables = reference runs (same order) followed by the projected run; per-run files linked. Output 2 (stage mac_stage2): MS_00c_eingang and MS_10_zellen with the projected labels, MS_10_je_probe recalculated with the function used by MS_10. Samples listed under mac_not_evaluable_samples (local cohort file) are left out of stage 2. Default: rows below the main lineage (subsets) are written for the reference runs only, because the projection onto fine clusters has to be validated separately (MP1_05 validate); with --subsets-with-projected-run they are written for all runs (sensitivity analysis). Then run MS_11 on the merged tables.  Usage: python MP1_06_merge.py [--subsets-with-projected-run]  
  *stages:* `mac_projection`  
  *reads:* `MH_02_ld_ereignisse.parquet`, `MK_01_ereignisse.parquet`, `MK_03_zuordnung.csv.gz`, `MP1_01_dead_per_sample.csv`, `MP1_04_input.parquet`, `MP1_05_project_assignment.csv`, `MS_10_zuordnung_feincluster.csv`  
  *writes:* `MH_02_ld_je_probe.csv`, `MS_00c_eingang.parquet`, `MS_10_je_probe.csv`, `MS_10_zellen.csv.gz`

## Spigelman groups x tissue (`05_spigelman_groups/`)

**`SG_01_groups_2x2.py`** – Spigelman groups (0-II vs III-IV) x tissue, paired (K1-K4 and interaction), both panels. Outputs: SG_01_kontraste.csv, SG_01_gruppen_je_spender.csv (internal).  
  *stages:* `mac_adenoma`, `mac_spigelman`, `nkt_final`, `nkt_spigelman`, `nkt_spigelman_input`, `spigelman_groups`  
  *reads:* `AN_04_paare.csv`, `MAN_01_je_probe.csv`, `MAN_01_kennwerte_familien.csv`, `MAN_01_paare.csv`, `MSP_01_klinik_je_spender.csv`, `NF_01_je_probe.csv`, `NF_01_kennwerte_familien.csv`, `SP_01_klinik_je_spender.csv`  
  *writes:* `SG_01_kontraste.csv`

**`run_spigelman_groups.sh`** – 

## Figures and tables (`06_figures_tables/`)

**`ES_01_figures_excel.py`** – Ranked results of both panels: all figures in Prism style (common/prism_style.py) and one workbook with all values per panel. Order per panel: 1 adenoma vs normal, 2 Spigelman groups (0-II vs III-IV) x tissue, 3 Spigelman associations, 4 scheme; within each part ranked by q. Display of stored results (NF_01/02/02b/07, MAN_01, SG_01, MSP_01-03). Neutral codes (S01...) instead of donor and sample codes.  
  *stages:* `figures`, `mac_adenoma`, `mac_spigelman`, `nkt_final`, `nkt_spigelman`, `nkt_spigelman_input`, `spigelman_groups`  
  *reads:* `AN_04_paare.csv`, `MAN_01_adenom_normal.csv`, `MAN_01_je_probe.csv`, `MAN_01_paare.csv`, `MSP_01_alle_tests.csv`, `MSP_01_klinik_je_spender.csv`, `MSP_01_werte_je_spender.csv`, `MSP_03_run_diagnose.csv`, `NF_01_je_probe.csv`, `NF_07_adn_rangliste.csv`, `NF_07_spigelman_signifikant.csv`, `SG_01_kontraste.csv`, `SP_01_klinik_je_spender.csv`, `SP_09_A_ie_vs_nichtie.csv`, `SP_09_je_probe.csv`  
  *writes:* `MAN_02_rangliste.csv`, `NKT_Prism_Werte.xlsx`

**`ES_02_annotation.py`** – Annotation figures per panel: 5_Annotation (final UMAPs/heat maps) and 6_Supplement_Vorclustering (pre-clustering, intermediate steps), and UMAPs coloured by run and by tissue (batch control) from stored UMAP coordinates.  
  *stages:* `figures`, `mac_base`, `mac_spigelman`, `mac_stage1`, `mac_stage2`, `nkt_analysis`  
  *reads:* `AN_02_proben.csv`, `AN_08_umap_punkte.csv.gz`, `MSP_01_excluded_samples.csv`, `MSP_01_proben.csv`, `MS_06_umap_gesamt.csv`, `MS_10_zellen.csv.gz`

**`ES_03_tables.py`** – Tables: A) patient characteristics per panel (Spigelman 0-II | III-IV | all | p), B) all statistics per panel in three parts (1 adenoma vs normal, paired; 2 Spigelman groups x tissue; 3 associations with Spigelman parameters), ranked by q. No donor codes. Outputs: Tabellen/Tabelle_A_Patientencharakteristik.xlsx, Tabelle_B_&lt;panel&gt;_Statistik.xlsx. The age row of table A is filled by ADD_03.  
  *stages:* `figures`, `mac_adenoma`, `mac_base`, `mac_spigelman`, `mac_stage2`, `nkt_analysis`, `nkt_final`, `nkt_spigelman`, `spigelman_groups`  
  *reads:* `AN_03_metacluster_pos_pct.csv`, `AN_24_je_probe.csv`, `MAN_01_adenom_normal.csv`, `MAN_01_je_probe.csv`, `MSP_01_alle_tests.csv`, `MSP_02_robustheit.csv`, `MSP_03_run_diagnose.csv`, `MS_10_je_probe.csv`, `NF_01_ad0_ad1.csv`, `NF_01_je_probe.csv`, `NF_02_spigelman_L3.csv`, `NF_02b_C_spigelman.csv`, `SG_01_kontraste.csv`, `SP_01_alle_tests.csv`, `SP_01_klinik_je_spender.csv`, `SP_11_Z4_spigelman.csv`, `SP_14_C_spigelman.csv`  
  *writes:* `Tabelle_A_Patientencharakteristik.xlsx`

**`ES_06_supplement_neutral.py`** – Supplementary control figures with neutral labels (no sample codes). NK/T artefact clusters per run, MAC live/dead gate, MAC plasma cells CD45-negative (MS_11).  
  *stages:* `figures`, `mac_stage1`, `mac_stage2`, `nkt_analysis`, `nkt_artefacts`  
  *reads:* `AN_02_proben.csv`, `CL_01_cluster.csv`, `MH_02_ld_ereignisse.parquet`, `MK_01_ereignisse.parquet`, `MS_00c_eingang.parquet`, `MS_10_zellen.csv.gz`, `MS_11_ereignisse.csv.gz`, `Run<…>_E*.npy`  
  *writes:* `V07_Plasmazellen_CD45neg_Vergleich.png`, `V08_LD-Gate_Kontrolle.png`, `V1<…>_Artefakt-Cluster_Run<…>.png`

**`HM_01_nkt_heatmaps_umap.py`** – NK/T annotation figures from the stored tables of AN_08: heat maps per sublineage (N03) and per cluster (N04), UMAP coloured by sublineage (N02) and by fine cluster (V01). No calculation; z-scores, cell numbers, colours and UMAP coordinates are read from AN_08.  
  *stages:* `figures`, `nkt_analysis`  
  *reads:* `AN_08_cluster_zuordnung.csv`, `AN_08_heatmap_sublinien_werte.csv`, `AN_08_heatmap_werte.csv`, `AN_08_umap_punkte.csv.gz`, `AN_08_zellen_sublinie.csv.gz`

**`HM_02_mac_heatmap.py`** – MAC main lineages: heat map of the weighted median marker expression per lineage (all runs, all measured samples; descriptive). z-score across rows (ddof = 1); markers ordered by hierarchical clustering (average linkage, Euclidean distance); "unassigned" is the last row.  
  *stages:* `figures`, `mac_stage2`  
  *reads:* `MS_00c_eingang.parquet`, `MS_10_zellen.csv.gz`  
  *writes:* `N00_values.csv`

**`HM_03_nk_character_exhaustion.py`** – Two NK/T figures and one table from stored results (values per sample are tested again and compared with the stored tables): Fig_NK_character: (A) NK receptors on IE-TRM vs non-IE CD8 Trm in normal mucosa (SP_09 A), (B) one share of the decomposition SP_14 C against the Spigelman sum (markers and share: local decision file figure_panels.yml); Fig_exhaustion_CD8Trm: PD-1, TIM-3, TIGIT, LAG-3 on CD8 Trm, adenoma vs normal (SP_11 Z3; q = BH over the functional markers); Table_expression_adenoma_vs_normal_CD8Trm.xlsx: all markers of SP_11 Z3.  
  *stages:* `figures`, `nkt_final`, `nkt_spigelman`, `nkt_spigelman_input`  
  *reads:* `AN_04_paare.csv`, `NF_01_je_probe.csv`, `SP_01_klinik_je_spender.csv`, `SP_09_A_ie_vs_nichtie.csv`, `SP_09_je_probe.csv`, `SP_11_Z3_adenom_vs_normal.csv`, `SP_11_kennwerte_je_probe.csv`, `SP_14_C_spigelman.csv`, `SP_14_C_werte_je_spender.csv`  
  *writes:* `Table_expression_adenoma_vs_normal_CD8Trm.xlsx`

**`run_figures_tables.sh`** – Figures, Prism workbooks, tables A and B.

## Additional analyses (`07_additional_analyses/`)

**`ADD_01_four_groups.py`** – Four groups: Spigelman stage (0-II / III-IV) x tissue (normal / adenoma). Kruskal-Wallis over the four cells and Dunn's test (global ranks, tie correction) for all six pairwise contrasts (K1-K4 and both diagonals); Benjamini-Hochberg over the whole family (all readouts x 6 contrasts); sensitivity: K1-K4 only (BH over readouts x 4). Effect size Cliff's delta (second vs first cell) with BCa bootstrap 95 % CI (B = 2000, seed 1234; Python and R read the same random matrices). Note: Kruskal-Wallis/Dunn treat the two samples of a patient as independent; the paired counterpart of K1/K2 is SG_01.  
  *stages:* `additional`, `figures`, `mac_adenoma`, `mac_spigelman`, `nkt_final`, `nkt_spigelman`  
  *reads:* `MAN_01_je_probe.csv`, `MAN_01_kennwerte_familien.csv`, `MSP_01_klinik_je_spender.csv`, `NF_01_je_probe.csv`, `NF_01_kennwerte_familien.csv`, `SP_01_klinik_je_spender.csv`  
  *writes:* `<…>_Vierergruppen_Prism_Werte.xlsx`, `ADD_01_bootstrap_U1.csv`, `ADD_01_bootstrap_U2.csv`, `ADD_01_daten_MAC.csv`, `ADD_01_daten_NKT.csv`, `ADD_01_vierergruppen.csv`

**`ADD_02_mac_cd45_gate_sensitivity.py`** – MAC sensitivity analysis: only cells inside the manual CD45 gate and without individually dead cells. Final cell labels (MS_10_zellen) stay unchanged; frequencies per sample are recalculated on the remaining events, then MAN_01 and its R check run on them. Output: &lt;additional&gt;/mac_cd45_gate/{stage2, adenoma_vs_normal}  
  *stages:* `additional`, `mac_stage1`, `mac_stage2`  
  *reads:* `MH_02_ld_ereignisse.parquet`, `MS_00c_eingang.parquet`  
  *writes:* `MS_10_je_probe.csv`, `MS_10_zellen.csv.gz`

**`ADD_03_age.py`** – Age at sampling (exploratory): table A, association of age with all readouts, age vs Spigelman, age adjustment of the Spigelman associations. - Readouts and sample set: main analysis of both panels (NF_01; MAN_01 without samples &lt; 500 CD45+ events). - Per tissue (normal, adenoma, difference adenoma - normal of complete pairs) Spearman correlation (n &gt;= 10, values not constant); Benjamini-Hochberg per panel x family x tissue (MAC: family x metric). - Age vs Spigelman per panel (patient level): Spearman (age, Spigelman sum), Mann-Whitney (age, stage 0-II vs III-IV). - Age adjustment of all Spigelman associations with q &lt; 0.05 (NK/T: NF_07; MAC: MSP_01): partial Spearman correlation = rank regression rank(y) ~ rank(x) + rank(age) (P from t with n - 3 degrees of freedom; identity of both forms is asserted). - Table A: median (IQR) of age per Spigelman group; Mann-Whitney 0-II vs III-IV. Input: FAP_REF_AGE_TABLE (local xlsx, sheet "Alter", columns Pseudonym_ID and Alter_bei_Entnahme_Jahre).  
  *stages:* `additional`, `nkt_spigelman_input`  
  *reference inputs:* `AGE_TABLE`  
  *reads:* `AN_04_paare.csv`, `MAN_01_adenom_normal.csv`, `MAN_01_je_probe.csv`, `MAN_01_kennwerte_familien.csv`, `MAN_01_paare.csv`, `MSP_01_alle_tests.csv`, `MSP_01_klinik_je_spender.csv`, `MSP_01_werte_je_spender.csv`, `NF_01_je_probe.csv`, `NF_01_kennwerte_familien.csv`, `NF_07_spigelman_signifikant.csv`, `SP_01_klinik_je_spender.csv`  
  *writes:* `ADD_03_age_association.csv`, `ADD_03_age_vs_spigelman.csv`, `ADD_03_internal_age.csv`, `ADD_03_internal_values.csv`, `ADD_03_spigelman_age_adjusted.csv`, `ADD_03_table_a_age.csv`

**`ADD_04_cd45ra_state.py`** – Family F6 (exploratory): CD45RA as a state within the sublineage CD8 Trm. Readouts per sample (&gt;= 30 CD8 Trm): CD45RA+ (% of CD8 Trm) and CD45RA+ CD45RO- (% of CD8 Trm); fixed thresholds, arcsinh/6000. Tests as NF_01 (paired Wilcoxon, r_rb with the same bootstrap matrix, BH within F6 per variant). Run diagnostics: median per run and tissue, Kruskal-Wallis across runs, paired tests leaving out single runs (settings.yml) and leaving out the patient with the highest share of one metacluster (settings.yml).  
  *stages:* `additional`, `nkt_analysis`, `nkt_final`  
  *reference inputs:* `NKT_THRESHOLDS`  
  *reads:* `AN_02_proben.csv`, `AN_04_paare.csv`, `AN_08_zellen_sublinie.csv.gz`, `NF_01_je_probe.csv`, `NF_bootstrap_U.csv`  
  *writes:* `ADD_04_by_run.csv`, `ADD_04_per_sample.csv`, `ADD_04_tests.csv`

**`ADD_05_gate_composition.py`** – Composition of every threshold gate of family F1 by cluster-defined sublineage (descriptive, no test), and share of CD69+ CD103+ cells in the sublineage CD8 CD45RA+ (CD45RO-). Cell level: FINAL_K and the fixed assignment of AN_08; gates as in AN_05 (level T = CD3+, level N = CD3-). Check: gate percentages per sample = AN_05; rows sum to 100 %.  
  *stages:* `additional`, `figures`, `nkt_analysis`  
  *reference inputs:* `NKT_SPECTRA_DIR`, `NKT_THRESHOLDS`  
  *reads:* `AN_02_proben.csv`, `AN_05_populationen_je_probe.csv`, `AN_08_zellen_sublinie.csv.gz`  
  *writes:* `ADD_05_composition.csv`, `ADD_05_crosstab_CD8TRM_gated.csv`, `ADD_05_summary.csv`, `S05_gate_composition.xlsx`

**`ADD_06_mac_dead_fraction.py`** – MAC panel: fraction of dead events per acquisition run (descriptive). Dead = flag of MH_02 (reference runs: gate "LD"; projected run: outside "viable"). Per run: pooled fraction (unweighted) and median of the sample fractions, for (a) all events of the event set and (b) events inside the manual CD45 gate.  
  *stages:* `additional`, `mac_spigelman`, `mac_stage1`, `mac_stage2`  
  *reads:* `MH_02_ld_ereignisse.parquet`, `MK_01_ereignisse.parquet`, `MSP_01_excluded_samples.csv`, `MS_10_je_probe.csv`  
  *writes:* `ADD_06_dead_fraction.csv`

**`ADD_07_exhaustion_heatmap.py`** – Exhaustion/inhibitory receptors and HLA-DR, adenoma vs normal (paired), for CD4 T, CD8 T, CD8 Trm, non-IE CD8 Trm, IE-TRM and NK (exploratory). Method as SP_11 Z3: median asinh(x/6000) per sample and population (&gt;= 30 cells); FOXP3, CXCR5, CD223 and granzyme B not evaluated in samples with the FOXP3 staining artefact; delta z = median over pairs of (adenoma - normal) / SD of the marker over all samples of the population; paired Wilcoxon test; BH per population over the functional markers (identity markers are descriptive). No centring per run: both samples of a patient were acquired in the same run. Checks: medians recalculated from FCS = SP_11; tests of the three CD8 Trm rows = SP_11 Z3.  
  *stages:* `additional`, `nkt_spigelman`, `nkt_spigelman_input`  
  *reference inputs:* `NKT_SPECTRA_DIR`, `NKT_THRESHOLDS`  
  *reads:* `AN_01b_foxp3_proben.txt`, `AN_02_proben.csv`, `AN_04_paare.csv`, `AN_08_zellen_sublinie.csv.gz`, `AN_24_je_probe.csv`, `SP_11_Z3_adenom_vs_normal.csv`, `SP_11_kennwerte_je_probe.csv`  
  *writes:* `ADD_07_all_tests.csv`, `ADD_07_pct_positive_CD8Trm.csv`, `ADD_07_per_sample.csv`, `Table_S_exhaustion_heatmap_values.csv`

**`ADD_08_t_lineages_pct_t.py`** – Main T-cell lineages from clustering (AN_08) as percentage of all T cells, adenoma vs normal (family F7, additional, formed after the main analysis). Same assignment, samples and pairs as the main analysis; tests as NF_01, BH over the five lineages; second variant without follicle-suspect samples; share of zeros per run for control.  
  *stages:* `additional`, `nkt_analysis`, `nkt_final`  
  *reads:* `AN_02_proben.csv`, `AN_04_paare.csv`, `AN_08_zellen_sublinie.csv.gz`, `AN_24_je_probe.csv`, `NF_01_je_probe.csv`, `NF_bootstrap_U.csv`  
  *writes:* `ADD_08_per_sample.csv`, `ADD_08_tests.csv`, `ADD_08_zeros_by_run.csv`, `Fig_T_lineages_pct_of_T_cells.*`, `Table_T_lineages_pct_of_T_cells.xlsx`

**`ADD_09_follicle_criterion.py`** – Figure of the follicle criterion: B-like cells per tissue with the threshold, and against CXCR5+ CD4 T cells and CD8 Trm. No new tests; correlations are checked against NB_02.  
  *stages:* `additional`, `nkt_analysis`, `nkt_bcells`, `nkt_final`  
  *reads:* `AN_04_paare.csv`, `NB_02_F1_signatur.csv`, `NB_02_kennzahlen_je_probe.csv`, `NF_01_ad0_ad1.csv`, `NF_01_je_probe.csv`  
  *writes:* `ADD_09_correlations.csv`, `Fig_follicle_criterion.*`

**`ADD_10_gating_example.py`** – Manual gates and threshold gates of one example sample as FlowJo-like density plots; started by hand with the sample code and the workspaces of GS_01. Numbers are checked against GS_01 and AN_05. The figure files carry no sample code.  
  *stages:* `additional`, `nkt_analysis`, `nkt_artefacts`, `nkt_final`, `nkt_gating`  
  *reference inputs:* `NKT_THRESHOLDS`  
  *reads:* `AN_05_populationen_je_probe.csv`, `CL_01_mitglied/<…>.npy`, `GS_01_mitglied/<…>.npy`, `GS_01_zahlen.csv`, `NF_01_je_probe.csv`, FlowJo workspaces  
  *writes:* `ADD_10_internal_numbers.csv`, `Fig_pregating.*`, `Fig_threshold_gating.*`

**`ADD_12_mac_without_follicle_suspect.py`** – MAC sensitivity analysis: adenoma vs normal and all Spigelman associations without the samples that are follicle-suspect in the NK/T panel (transferred by donor and tissue). Reproduces MAN_01 and MSP_01 with all samples as a check.  
  *stages:* `additional`, `mac_adenoma`, `mac_spigelman`, `nkt_final`  
  *reads:* `MAN_01_adenom_normal.csv`, `MAN_01_je_probe.csv`, `MAN_01_kennwerte_familien.csv`, `MSP_01_alle_tests.csv`, `MSP_01_klinik_je_spender.csv`, `MSP_01_werte_je_spender.csv`, `NF_01_je_probe.csv`  
  *writes:* `ADD_12_adenoma_normal.csv`, `ADD_12_sample_status.csv`, `ADD_12_spigelman.csv`

**`ADD_13_run_balance.py`** – Balance of the patients between the runs: age and Spigelman sum by run (Kruskal-Wallis), sex by run (exact Fisher-Freeman-Halton test), Spigelman sum by sex (Mann-Whitney U), both panels, descriptive.  
  *stages:* `additional`, `mac_adenoma`, `mac_spigelman`, `nkt_analysis`, `nkt_final`, `nkt_spigelman`  
  *reference inputs:* `AGE_TABLE`  
  *reads:* `AN_24_geschlecht_je_spender.csv`, `MAN_01_je_probe.csv`, `MSP_01_klinik_je_spender.csv`, `NF_01_je_probe.csv`, `SP_01_klinik_je_spender.csv`  
  *writes:* `ADD_13_run_balance.csv`

**`ADD_14_mac_gating_example.py`** – Manual gates of one example sample of the MAC panel (singlets, CD45+ leukocytes) as FlowJo-like density plots; started by hand with the sample code. Numbers are checked against MC_01. The figure file carries no sample code.  
  *stages:* `additional`, `mac_adenoma`, `mac_cd45`  
  *reference inputs:* `MAC_WSP_CD45`  
  *reads:* `MAN_01_je_probe.csv`, `MC_01_zaehlung_python.csv`, FlowJo workspace  
  *writes:* `ADD_14_internal_numbers.csv`, `Fig_mac_gating.*`

**`run_additional.sh`** – Additional analyses; run after 06_figures_tables (ADD_03 completes table A and the Prism workbooks).

**`run_mac_run_sensitivity.sh`** – MAC sensitivity analyses on the cell assignment:  bash run_mac_run_sensitivity.sh &lt;reference_only | all_subsets&gt; reference_only: without the projected run (stage 1/2 = reference solution);  all_subsets: subsets also with the projected run (MP1_06 --subsets-with-projected-run). Repeats the MAC statistics in a separate work folder; stages not listed are read from the main analysis.

## Shared modules (`common/`)

**`fapcfg.R`** – Central configuration for the R scripts; same interface as common/fapcfg.py (see the description there). Usage: source(file.path(&lt;script folder&gt;, "..", "common", "fapcfg.R"))

**`fapcfg.py`** – Central configuration: paths, stage folders, reference files, method settings and the local cohort file. No path, sample code or donor code appears in the analysis scripts. Everything comes from environment variables or from files: FAP_DATA_ROOT folder with the measured data (NK_Run_&lt;r&gt;/, NK_Run_&lt;r&gt;_entmischt/, MAC_Run_&lt;r&gt;/, MAC_Run_&lt;r&gt;_entmischt/, MAC_WLSM_Sony/) FAP_WORK_ROOT root of all intermediate and final results (default: $FAP_DATA_ROOT/analysis) FAP_STAGE_&lt;KEY&gt; optional: redirect a single stage folder (e.g. FAP_STAGE_NKT_FINAL) FAP_REF_&lt;KEY&gt; reference files (spectra, thresholds, template FCS, FlowJo workspaces, clinical table) FAP_COHORT local YAML describing the cohort (default config/cohort.yml, not in the repository; template config/cohort.example.yml) FAP_CLINICAL_SOURCES local YAML with the sources for sex (default config/clinical_sources.yml, not in the repository) FAP_DECISIONS local folder with the analyst decisions (default config/decisions/, not in the repository; templates config/decisions_example/) FAP_SETTINGS method settings (default config/settings.yml, part of the repository) common/fapcfg.R implements the same interface for R.

**`figure_style.py`** – Heat map and point-plot helpers with a fixed final width of 16 cm, Arial and text &gt;= 7 pt; includes a check for text size and overlap.

**`flowjo_gates.py`** – Read gates and transformations from a FlowJo workspace and evaluate them event by event. Polygon gates are tested in the transformed (biexponential) space of the workspace; above 0.9 x maxRange the transformation is continued as in CytoML/flowWorkspace, because hand-drawn vertices can lie above the nominal range.

**`labels.py`** – Names of readouts and populations in figures and tables (display layer; no calculation). Stage tables keep their original German keys. Figure and table scripts call `activate()`: it renames the keys while tables are read (label_keys.yml) and rewrites the visible text of matplotlib figures (`display`). `relabel_workbook` does the same for text cells of a workbook.

**`multiplicity.py`** – Benjamini-Hochberg adjustment used by all scripts.

**`prism_style.py`** – Figure style for paired comparisons adenoma (Ad1) vs normal (Ad0): bold Arial, strong black axes without grid, Ad0 dark blue, Ad1 dark red, grey pair lines, median as black bar, q above a bracket between the groups. Follicle-suspect samples (if given): triangle in the tissue colour.

**`run_style.py`** – Colours and markers per acquisition run for any number of runs (the lists are repeated if there are more runs than entries).

## Synthetic example (`examples/synthetic/`)

**`auto_decisions.py`** – Rule-based stand-in for the analyst decisions, for the synthetic test data only (with real data these decisions are made by a person, see docs/PIPELINE.md). Usage: python auto_decisions.py start | metaclusters | fine start copies config/decisions_example/ to $FAP_DECISIONS metaclusters after MS_02: group of each metacluster = marker rule on the share of positive cells fine after MS_06: fine cluster -&gt; proposal of MS_06 (lineage, subset)  
  *stages:* `mac_stage2_reference`  
  *reads:* `MS_00_eingang.parquet`, `MS_02_cluster.csv.gz`

**`make_synthetic_data.py`** – Synthetic test data for the pipeline from the unmixed, gated files onwards (NK/T and MAC panel). Everything is RANDOM and INVENTED: donor codes 9901-9918, cell types with arbitrary frequencies, expression drawn from two normal distributions (negative / positive), clinical values drawn at random and independent of the cells. The data do not imitate any real distribution and have no meaning; they only show the expected file formats and allow a technical test (run_smoke_test.sh). Usage: python make_synthetic_data.py &lt;output folder&gt; Creates data/ (FCS files of the versions read by the pipeline), work/ (tables that normally come from the manual FlowJo gates: GS_01, MK_01, MH_02, MP1_01/02), ref/ (spectra, thresholds, clinical tables) and env.sh (environment variables for this data set).  
  *writes:* `GS_01_zahlen.csv`, `MH_02_ld_ereignisse.parquet`, `MH_02_ld_je_probe.csv`, `MK_01_ereignisse.parquet`, `MK_01_schwellen.csv`, `MP1_01_dead_per_sample.csv`, `age.xlsx`, `marker_fluorochrome.csv`, `sex.xlsx`, `thresholds.csv`

**`run_smoke_test.sh`** – Technical test of the pipeline with random data (make_synthetic_data.py): from the unmixed files with gate tables to statistics, figures and tables. Not covered: unmixing, FlowJo workspaces (GS_*, MB_*, MC_*, MH_*, MK_01, MP1_01/02, MK_R03/R04), residual-spillover page.  Results have no meaning. Usage: bash run_smoke_test.sh &lt;empty output folder&gt;      (FAP_PYTHON = Python interpreter, Rscript on the PATH)

## Tools (`tools/`)

**`check_public.py`** – Pre-publication check: the repository may contain code, configuration templates and documentation only. Scans every file below the repository folder (file names and contents, including HTML) for 1. data files (FCS, workspaces, tables, images, Parquet/NumPy, archives, ...), system files, unknown file types, CSV files with data rows, HTML files with embedded data; 2. sample codes (run + well) and donor-code patterns; 3. absolute paths with user or drive names; 4. e-mail addresses; 5. numbers and words that look like results (a reader must still look through texts and figures; the patterns find typical cases only): directions, fixed counts, p/q values other than significance levels, correlation coefficients, sample sizes, percentages with decimals in documentation; 6. calendar dates and time stamps (history belongs to the version control system); 7. private terms (names, real codes) from a LOCAL list: file given by CHECK_PUBLIC_TERMS (keep it outside the repository), one term per line. Usage: CHECK_PUBLIC_TERMS=/local/private_terms.txt python tools/check_public.py [repository folder] exit code 0 = no findings Justified exceptions are listed in EXCEPTIONS (file, category, pattern, reason).

**`reproduction_package.py`** – Reproduction package for the original analysis: `build` collects all inputs besides the raw FCS files, stored clusters, expected tables and checksums; `check` tests completeness; `compare` compares recalculated with expected tables. The package contains data of individual samples and is never part of the repository.  
  *writes:* `RAW_FCS.csv`, `PACKAGE_FILES.csv`, `env.sh`, `comparison_with_expected.csv`

**`reproduce_original.sh`** (main folder) – Original analysis from the raw FCS files with this package, in sections, up to the comparison with the expected tables.

## Independent checks in R (`tests/`)

**`ADD_R01_four_groups.R`** – Independent R check of ADD_01: assignment to the four cells from the stage tables, Kruskal-Wallis (stats), Dunn (rstatix::dunn_test, unadjusted), Cliff's delta, BCa interval (same random matrices), Benjamini-Hochberg per family (6 or 4 contrasts). Tolerance 1e-9.  
  *stages:* `additional`, `mac_adenoma`, `mac_spigelman`, `nkt_final`, `nkt_spigelman`  
  *reads:* `ADD_01_bootstrap_U1.csv`, `ADD_01_bootstrap_U2.csv`, `ADD_01_daten_MAC.csv`, `ADD_01_daten_NKT.csv`, `ADD_01_vierergruppen.csv`, `MAN_01_je_probe.csv`, `MAN_01_kennwerte_familien.csv`, `MSP_01_klinik_je_spender.csv`, `NF_01_je_probe.csv`, `NF_01_kennwerte_familien.csv`, `SP_01_klinik_je_spender.csv`

**`ADD_R03_age.R`** – Independent R check of ADD_03: values per tissue rebuilt from the stage tables; Spearman (ranks, t approximation), Benjamini-Hochberg per panel x family x tissue, table A (median, range, wilcox.test), age vs Spigelman, partial Spearman correlation via lm on ranks. Tolerance 1e-9.  
  *stages:* `additional`, `mac_adenoma`, `mac_spigelman`, `nkt_final`, `nkt_spigelman`, `nkt_spigelman_input`  
  *reference inputs:* `AGE_TABLE`  
  *reads:* `AN_04_paare.csv`, `MAN_01_je_probe.csv`, `MAN_01_kennwerte_familien.csv`, `MAN_01_paare.csv`, `MSP_01_klinik_je_spender.csv`, `NF_01_je_probe.csv`, `NF_01_kennwerte_familien.csv`, `SP_01_klinik_je_spender.csv`

**`ADD_R04_cd45ra_state.R`** – Independent R check of ADD_04: readouts per sample from the FCS files (flowCore), paired Wilcoxon test, r_rb, bootstrap interval (same matrix), BH per variant, medians per run and Kruskal-Wallis across runs. Tolerance 1e-9.  
  *stages:* `additional`, `nkt_analysis`, `nkt_final`  
  *reference inputs:* `NKT_THRESHOLDS`  
  *reads:* `ADD_04_by_run.csv`, `ADD_04_tests.csv`, `AN_02_proben.csv`, `AN_04_paare.csv`, `AN_08_zellen_sublinie.csv.gz`, `NF_01_je_probe.csv`, `NF_bootstrap_U.csv`

**`ADD_R05_gate_composition.R`** – Independent R check of ADD_05: composition of the F1 gates by cluster sublineage from the FCS files (flowCore), gates as in AN_05. Tolerance 1e-9.  
  *stages:* `additional`, `nkt_analysis`  
  *reference inputs:* `NKT_SPECTRA_DIR`, `NKT_THRESHOLDS`  
  *reads:* `ADD_05_summary.csv`, `AN_02_proben.csv`, `AN_05_populationen_je_probe.csv`, `AN_08_zellen_sublinie.csv.gz`

**`ADD_R06_mac_dead_fraction.R`** – Independent R check of ADD_06 (fraction of dead events per MAC run). Tolerance 1e-9.  
  *stages:* `additional`, `mac_spigelman`, `mac_stage1`, `mac_stage2`  
  *reads:* `ADD_06_dead_fraction.csv`, `MH_02_ld_ereignisse.parquet`, `MK_01_ereignisse.parquet`, `MSP_01_excluded_samples.csv`, `MS_10_je_probe.csv`

**`ADD_R08_t_lineages_pct_t.R`** – Independent R check of ADD_08: percentages counted again from the cell table, pairs rebuilt from the sample list, tests, rank-biserial correlation, bootstrap interval, BH, zeros per run. Tolerance 1e-9.  
  *stages:* `additional`, `nkt_analysis`, `nkt_bcells`, `nkt_final`  
  *reads:* `ADD_08_per_sample.csv`, `ADD_08_tests.csv`, `ADD_08_zeros_by_run.csv`, `AN_02_proben.csv`, `AN_04_paare.csv`, `AN_08_zellen_sublinie.csv.gz`, `NB_01_je_probe.csv`, `NF_bootstrap_U.csv`

**`ADD_R12_mac_without_follicle_suspect.R`** – Independent R check of ADD_12: flag from the share of B-like cells, transfer to the MAC samples, pairs, tests, associations, BH. Tolerance 1e-9.  
  *stages:* `additional`, `mac_adenoma`, `mac_spigelman`, `nkt_analysis`, `nkt_bcells`  
  *reads:* `ADD_12_adenoma_normal.csv`, `ADD_12_sample_status.csv`, `ADD_12_spigelman.csv`, `AN_02_proben.csv`, `MAN_01_je_probe.csv`, `MSP_01_klinik_je_spender.csv`, `MSP_01_proben.csv`, `MSP_01_werte_je_spender.csv`, `NB_01_je_probe.csv`

**`ADD_R13_run_balance.R`** – Independent R check of ADD_13 (kruskal.test, exact fisher.test, wilcox.test; age read with readxl). Tolerance 1e-9.  
  *stages:* `additional`, `mac_spigelman`, `nkt_analysis`, `nkt_spigelman`  
  *reference inputs:* `AGE_TABLE`  
  *reads:* `ADD_13_run_balance.csv`, `AN_02_proben.csv`, `AN_24_geschlecht_je_spender.csv`, `MSP_01_klinik_je_spender.csv`, `MSP_01_proben.csv`, `SP_01_klinik_je_spender.csv`

**`AN_R01b_foxp3.R`** – Independent R check of AN_01b: read FCS with flowCore, analysis cells from AN_01_zuordnung, count FOXP3+ among CD3+, compare the lists.  
  *stages:* `nkt_analysis`  
  *reference inputs:* `NKT_THRESHOLDS`  
  *reads:* `AN_01_proben.csv`, `AN_01b_foxp3_je_probe.csv`, `AN_01b_foxp3_proben.txt`

**`AN_R05_check.R`** – Independent check (R/flowCore) of AN_04 and AN_05: (1) cluster fractions counted from AN_03_zuordnung, paired Wilcoxon and BH per level -&gt; compared with AN_04_ad0_ad1_cluster.csv (2) threshold populations with an own gate reading (CytoML, GS_R01), artefact flags of CL_01, Lin- and CD3 threshold -&gt; compared with AN_05  
  *stages:* `nkt_analysis`, `nkt_artefacts`, `nkt_gating`  
  *reference inputs:* `NKT_THRESHOLDS`  
  *reads:* `AN_02_proben.csv`, `AN_03_zuordnung.csv.gz`, `AN_04_ad0_ad1_cluster.csv`, `AN_04_paare.csv`, `AN_05_ad0_ad1_populationen.csv`, `AN_05_populationen_je_probe.csv`, `Run<…>_<…>.npy`, `Run<…>_<…>.txt`  
  *writes:* `AN_R05_abgleich_cluster.csv`, `AN_R05_abgleich_populationen.csv`

**`AN_R08_check.R`** – Independent check (R) of AN_08: sublineages assigned cell-wise by the same rules (container per node), heat-map medians and z-scores recalculated from the cells  
  *stages:* `nkt_analysis`  
  *reference inputs:* `NKT_THRESHOLDS`  
  *reads:* `AN_02_proben.csv`, `AN_03_zuordnung.csv.gz`, `AN_08_heatmap_sublinien_werte.csv`, `AN_08_heatmap_werte.csv`, `AN_08_schwellen_ungefaerbt.csv`, `AN_08_zellen_sublinie.csv.gz`

**`AN_R11_ilc_cd127.R`** – Independent check (R) of AN_11: own CytoML gate (GS_R01), same rules (thresholds from unstained samples per sample/version), paired Wilcoxon and BH per version  
  *stages:* `nkt_analysis`, `nkt_artefacts`, `nkt_gating`  
  *reference inputs:* `NKT_THRESHOLDS`  
  *reads:* `AN_02_proben.csv`, `AN_04_paare.csv`, `AN_11_ilc_ad0_ad1.csv`, `Run<…>_<…>.npy`, `Run<…>_<…>.txt`  
  *writes:* `AN_R11_abgleich.csv`

**`AN_R14_abundance.R`** – Independent check (R) of AN_14: fractions per sublineage counted again (sublineages checked by AN_R08), paired Wilcoxon, BH  
  *stages:* `nkt_analysis`  
  *reads:* `AN_04_paare.csv`, `AN_08_zellen_sublinie.csv.gz`, `AN_14_abundanz_ad0_ad1.csv`

**`AN_R15_expression.R`** – Independent check (R/flowCore) of AN_15: readouts (median arcsinh per sample and sublineage, &gt;= 30 cells) from the FCS files, paired Wilcoxon, BH over all tests  
  *stages:* `nkt_analysis`  
  *reads:* `AN_02_proben.csv`, `AN_04_paare.csv`, `AN_08_zellen_sublinie.csv.gz`, `AN_15_expression_ad0_ad1.csv`  
  *writes:* `AN_R15_abgleich.csv`

**`AN_R24_ie_trm_sex.R`** – Independent check of AN_24: sex read from the local sources (donor code and sex only), CD8 Trm cells from FCS (flowCore), thresholds per run and marker with mclust (2 components, unequal variances) = posterior 0.5 between the means; IE-TRM fractions and Mann-Whitney recalculated.  
  *stages:* `nkt_analysis`  
  *reads:* `AN_01_proben.csv`, `AN_08_zellen_sublinie.csv.gz`, `AN_24_gmm_schwellen.csv`, `AN_24_je_probe.csv`, `AN_24_tests.csv`

**`CL_R01_check.R`** – Independent check (R/flowCore) of CL_01: manual gate from the CytoML reading (GS_R01_mitglied), own feature calculation, assignment to the nearest centre (CL_01_zentren_roh and scaling), own cluster metrics and artefact rule; compared with Python per event and per cluster.  
  *stages:* `nkt_artefacts`, `nkt_gating`  
  *reference inputs:* `NKT_SPECTRA_DIR`  
  *reads:* `CL_01_cluster.csv`, `CL_01_skalierung.csv`, `CL_01_zentren_roh.csv`, `Run<…>_<…>.npy`  
  *writes:* `CL_R01_abgleich_je_probe.csv`

**`ES_R01_check.R`** – R check of the workbooks of ES_01: paired and group sheets against NF_01/MAN_01, K1/K2 per group recalculated from the group sheets (= SG_01).  
  *stages:* `figures`, `mac_adenoma`, `mac_spigelman`, `nkt_final`, `nkt_spigelman_input`, `spigelman_groups`  
  *reads:* `AN_04_paare.csv`, `MAN_01_je_probe.csv`, `MAN_01_paare.csv`, `MSP_01_klinik_je_spender.csv`, `NF_01_je_probe.csv`, `SG_01_kontraste.csv`

**`ES_R03_check_tables.R`** – Independent R check of table A (patient characteristics) and table B (completeness, values = sources, order).  
  *stages:* `figures`, `mac_adenoma`, `mac_spigelman`, `mac_stage2`, `nkt_analysis`, `nkt_final`, `nkt_spigelman`, `spigelman_groups`  
  *reads:* `AN_24_je_probe.csv`, `MAN_01_adenom_normal.csv`, `MAN_01_je_probe.csv`, `MSP_01_alle_tests.csv`, `MS_10_je_probe.csv`, `NF_01_ad0_ad1.csv`, `NF_01_je_probe.csv`, `NF_07_spigelman_signifikant.csv`, `SG_01_kontraste.csv`, `SP_01_klinik_je_spender.csv`, `Tabelle_A_Patientencharakteristik.xlsx`

**`GS_R01_gates_cytoml.R`** – Second, independent reading of the manual gating (CytoML/flowWorkspace): membership in the last gate (lymphocytes) per stained sample, compared event by event with FlowKit (GS_01_mitglied) and with the FlowJo counts  
  *stages:* `nkt_gating`  
  *writes:* `GS_R01_abgleich.csv`

**`MAN_R01_check.R`** – Independent R check of MAN_01: readouts from MS_10_je_probe (weighted/unweighted, denominator rules), pairs, Wilcoxon, r_rb, bootstrap interval, BH, run dominance from MS_10_zellen. Usage: Rscript MAN_R01_check.R  
  *stages:* `mac_adenoma`, `mac_spigelman`, `mac_stage2`  
  *reads:* `MAN_01_adenom_normal.csv`, `MAN_01_je_probe.csv`, `MAN_01_kennwerte_familien.csv`, `MAN_01_run_dominanz.csv`, `MAN_bootstrap_U.csv`, `MSP_01_klinik_je_spender.csv`, `MSP_01_proben.csv`, `MS_10_je_probe.csv`, `MS_10_zellen.csv.gz`, `MS_10_zuordnung_feincluster.csv`

**`MB_R02_wsp_check.R`** – Independent check of the MAC workspace (MB_02) with CytoML/flowWorkspace: event counts per sample and gate against the Python counts (_gates.csv). Criterion: difference &lt;= 0.1 % of the gate per sample (events on the edge).  
  *stages:* `mac_base`  
  *reads:* `_gates.csv`  
  *writes:* `_zaehlung_R.csv`

**`MB_R03_gate2_check.R`** – Check of MB_03: GATE2 = V3_AF, only viability = V3_WLS, column by column  
  *stages:* `mac_base`

**`MC_R00_manual_wsp_counts.R`** – Counts of all gates in the workspace adjusted by hand, per group with its own path.  
  *stages:* `mac_cd45`  
  *reads:* `MC_01_zaehlung_python.csv`

**`ME_R09_af_choice_check.R`** – Independent R check of ME_09: metrics on the learning run (rSD of unstained, separation index, T-cell median), choice per marker, criteria K1-K4 for WS and WS_F1 on the other runs.  
  *stages:* `mac_cd45`, `mac_unmixing`  
  *reads:* `<…> *.fcs`, `F<…> *.fcs`, `MC_01_ereignisse.parquet`, `ME_09_af_wahl.csv`  
  *writes:* `ME_R09_af_wahl.csv`, `ME_R09_kriterien_nutzergate.csv`

**`ME_R10_ws_f1_check.R`** – Check of WS_F1: every column equals its source (WS or WS_AF by the choice recalculated in ME_R09), same number of events.  
  *stages:* `mac_unmixing`  
  *reads:* `*.fcs`, `ME_R09_af_wahl.csv`

**`MH_R01_wsp_check.R`** – Independent R check of the live/dead workspace with CytoML: counts of Single Cells and of the CD45 gate per stained sample. Single Cells can differ by up to about one per cent between Python and CytoML (events above the display range outside the CD45 gate); the CD45 gate itself agrees.  
  *stages:* `mac_stage1_reference`  
  *reference inputs:* `MAC_WSP_LD`  
  *reads:* `MH_02_ld_je_probe.csv`  
  *writes:* `MH_R01_zaehlung.csv`

**`MK_R03_check.R`** – Independent R check of MK_01/MK_03. (1) thresholds: singlet gates with CytoML from the workspace on the unstained half B -&gt; indices; values from WS_F1_K1220V (same events checked); 99.5th percentile per marker, SSC limit (own histogram function) and viability per SSC zone. Compared with MK_01_schwellen.csv. (2) classes and counts from the Python cluster assignment (MK_02) with own R thresholds; compared with MK_03. (3) suspicion groups (decision file mac_suspicion_groups.yml) with an own point-in-polygon test; compared per cluster.  
  *stages:* `mac_stage1_reference`  
  *reference inputs:* `MAC_WSP_CD45`, `MAC_WSP_LD`  
  *reads:* `<…> *.fcs`, `F<…> *.fcs`, `MH_02_ld_ereignisse.parquet`, `MK_01_ereignisse.parquet`, `MK_01_schwellen.csv`, `MK_02_run<…>_kofaktoren.csv`, `MK_02_run<…>_zuordnung.csv.gz`, `MK_03_cluster.csv`, `MK_03_je_probe.csv`, `mac_suspicion_groups.yml`  
  *writes:* `MK_R03_gruppen_vergleich.csv`, `MK_R03_klassen_vergleich.csv`, `MK_R03_ld.csv.gz`, `MK_R03_schwellen_vergleich.csv`, `MK_R03_zaehlung_vergleich.csv`

**`MK_R04_check_suspected.R`** – Independent R recalculation of the suspicion patterns V1-V6 and V8 from events, R thresholds (MK_R03) and the Python cluster assignment. V7 (groups) is checked by MK_R03. Compared with MK_04_artefakt_verdacht.csv.  
  *stages:* `mac_stage1_reference`  
  *reference inputs:* `MAC_SPECTRA_V3`  
  *reads:* `MK_01_ereignisse.parquet`, `MK_02_run<…>_kofaktoren.csv`, `MK_02_run<…>_zuordnung.csv.gz`, `MK_04_artefakt_verdacht.csv`, `MK_R03_ld.csv.gz`, `MK_R03_schwellen_vergleich.csv`  
  *writes:* `MK_R04_verdacht_vergleich.csv`

**`MSP_R01_check.R`** – Independent R check of MSP_01: own sample -&gt; donor assignment from the file names, clinical table with readxl/tidyxl, endpoints from MS_10_je_probe.csv/MS_11_je_probe.csv, own tests (cor.test asymptotic, wilcox.test with correction), BH, sensitivity S3/S4/PC+; compared with Python (n, effect, p, q).  
  *stages:* `mac_spigelman`, `mac_stage2`  
  *reference inputs:* `CLINICAL_XLSX`  
  *reads:* `MSP_01_alle_tests.csv`, `MSP_01_proben.csv`, `MSP_01_sensitivitaet.csv`, `MS_10_je_probe.csv`, `MS_10_zuordnung_feincluster.csv`, `MS_11_je_probe.csv`  
  *writes:* `MSP_R01_alle_tests_R.csv`

**`MSP_R03_check.R`** – Independent R check of MSP_02 (share of zeros, S3/S4, leave-one-run-out) and MSP_03 (runs with detection exact; own permutations within runs, tolerance 0.02 for p).  
  *stages:* `mac_spigelman`  
  *reads:* `MSP_01_klinik_je_spender.csv`, `MSP_01_proben.csv`, `MSP_01_werte_je_spender.csv`, `MSP_03_run_diagnose.csv`

**`MS_R06_check_labels.R`** – Independent R recalculation of the profile labels from the MS_05 assignment and the MS_00c values; compared with MS_06.  
  *stages:* `mac_stage2_reference`  
  *reads:* `MS_00c_eingang.parquet`, `MS_05_fein.csv.gz`, `MS_06_feincluster_labels.csv`, `MS_06_je_probe.csv`, `MS_06_zellen.csv.gz`

**`MS_R10_check.R`** – Independent R check of MS_10 (final assignment), cells from MS_06_zellen.csv.gz (fine clusters) and MS_00c (n_cd45_probe), fractions per sample recalculated; compared with MS_10_je_probe.csv.  
  *stages:* `mac_stage2_reference`  
  *reads:* `MS_00c_eingang.parquet`, `MS_06_zellen.csv.gz`, `MS_10_gepoolt.csv`, `MS_10_je_probe.csv`, `MS_10_zellen.csv.gz`, `mac_fine_clusters.yml`  
  *writes:* `MS_R10_vergleich.csv`

**`MS_R11_check.R`** – Independent R check of MS_11 (additional category CD45-negative plasma cells) and share of IgA+ IgM+ double positives (artefact measure).  
  *stages:* `mac_projection`, `mac_stage1`, `mac_stage2`  
  *reads:* `MH_02_ld_ereignisse.parquet`, `MK_01_ereignisse.parquet`, `MK_02_run<…>_kofaktoren.csv`, `MK_03_zuordnung.csv.gz`, `MP1_03_decisions.csv`, `MS_10_zellen.csv.gz`, `MS_11_ereignisse.csv.gz`, `MS_11_je_probe.csv`, `mac_stage1_clusters.yml`

**`NB_R01_check.R`** – Independent R check of NB_01 (own FCS reading, gate membership GS_01, artefacts CL_01, thresholds) and NB_02 (signature, Spigelman, key readouts).  
  *stages:* `nkt_analysis`, `nkt_artefacts`, `nkt_bcells`, `nkt_gating`, `nkt_spigelman`  
  *reference inputs:* `NKT_THRESHOLDS`  
  *reads:* `AN_01b_foxp3_proben.txt`, `AN_02_proben.csv`, `AN_05_populationen_je_probe.csv`, `AN_11_ilc_je_probe.csv`, `AN_14_abundanz_je_probe.csv`, `AN_24_je_probe.csv`, `GS_01_zahlen.csv`, `NB_01_je_probe.csv`, `NB_02_F1_signatur.csv`, `NB_02_neubewertung_lang.csv`, `Run<…>_<…>.npy`, `SP_01_klinik_je_spender.csv`  
  *writes:* `NB_R01_neubewertung_R.csv`

**`NB_R02_question2.R`** – R check of NB_02 (share of B-like cells adenoma vs normal, paired; vs Spigelman P1/P5 per tissue). Input: counts of NB_01 (checked by NB_R01).  
  *stages:* `nkt_analysis`, `nkt_bcells`, `nkt_spigelman`  
  *reads:* `AN_04_paare.csv`, `NB_01_je_probe.csv`, `NB_02_F2_gewebe_spigelman.csv`, `SP_01_klinik_je_spender.csv`

**`NF_R01_check.R`** – Independent R check of NF_01 (readouts from counts, paired tests with explicit `exact`, r_rb, bootstrap interval, BH), NF_02 (Spigelman, % L3), NF_02b (NK markers, % L3), NF_05 (AR/ER from FCS, flowCore) and the numbers shown in titles of NF_03. Usage: Rscript NF_R01_check.R  
  *stages:* `nkt_analysis`, `nkt_artefacts`, `nkt_bcells`, `nkt_final`, `nkt_gating`, `nkt_spigelman`  
  *reference inputs:* `NKT_THRESHOLDS`  
  *reads:* `AN_02_proben.csv`, `AN_04_paare.csv`, `AN_05_populationen_je_probe.csv`, `AN_11_ilc_je_probe.csv`, `AN_14_abundanz_je_probe.csv`, `AN_24_je_probe.csv`, `Fig3D_sensitivitaet.csv`, `GS_01_zahlen.csv`, `NB_01_je_probe.csv`, `NF_01_ad0_ad1.csv`, `NF_01_je_probe.csv`, `NF_02_spigelman_L3.csv`, `NF_02b_C_spigelman.csv`, `NF_03_titelwerte.csv`, `NF_05_geschlecht.csv`, `NF_05_je_probe.csv`, `NF_bootstrap_U.csv`, `Run<…>_<…>.npy`, `SP_01_klinik_je_spender.csv`, `SP_09_je_probe.csv`

**`NF_R06_check.R`** – R check of NF_06 (CD4+ among B-like cells) from FCS, flowCore.  
  *stages:* `nkt_analysis`, `nkt_artefacts`, `nkt_final`, `nkt_gating`  
  *reference inputs:* `NKT_THRESHOLDS`  
  *reads:* `AN_02_proben.csv`, `GS_01_zahlen.csv`, `NF_06_b_aehnlich_cd4.csv`, `Run<…>_<…>.npy`

**`NF_R07_check_prism.R`** – R check of the workbook of NF_07: (1) paired sheets = NF_01 values in the order of pairs, (2) Spigelman associations recalculated from the XY sheets (n, p, without follicle-suspect samples, without stage 0), (3) ranking = main analysis of NF_01.  
  *stages:* `nkt_final`, `nkt_spigelman_input`  
  *reads:* `AN_04_paare.csv`, `NF_01_ad0_ad1.csv`, `NF_01_je_probe.csv`

**`QM_R03_check_K.R`** – Independent check of QM_03 in R/flowCore. K is read from the TEXT export of the page, not from the JSON written by Python. Expected: WS_F1_K = WS_F1 solve(I+K) on the 33 markers; other columns and number of events equal. Usage: Rscript QM_R03_check_K.R &lt;export.txt&gt; &lt;target version&gt;  
  *stages:* `mac_qc`  
  *reference inputs:* `MAC_SPECTRA_V3`  
  *reads:* `*.fcs`

**`QN_R03_check_K.R`** – Independent check (R/flowCore) of QN_03: FINAL_K = FINAL (I+K)^-1 on markers and AF, other columns and number of events equal

**`SG_R01_check.R`** – Independent R check of SG_01 (K1-K4, interaction, effect sizes, BH) for both panels.  
  *stages:* `mac_adenoma`, `mac_spigelman`, `nkt_final`, `nkt_spigelman`, `nkt_spigelman_input`, `spigelman_groups`  
  *reads:* `AN_04_paare.csv`, `MAN_01_je_probe.csv`, `MAN_01_kennwerte_familien.csv`, `MAN_01_paare.csv`, `MSP_01_klinik_je_spender.csv`, `NF_01_je_probe.csv`, `NF_01_kennwerte_familien.csv`, `SG_01_kontraste.csv`, `SP_01_klinik_je_spender.csv`

**`SP_R01_check.R`** – Independent check of SP_01: clinical table with readxl (values) and tidyxl (yellow fill), Inputs from SP_00 (stage nkt_spigelman_input). endpoints with data.table, Spearman (cor.test, asymptotic) and Mann-Whitney (wilcox.test, asymptotic with correction), BH per area x tissue x parameter, main family, sensitivity S3; compared with Python (n, effect, p, q).  
  *stages:* `nkt_spigelman`, `nkt_spigelman_input`  
  *reference inputs:* `CLINICAL_XLSX`  
  *reads:* `AN_02_proben.csv`, `AN_04_ad0_ad1_cluster.csv`, `AN_04_anteile_je_probe.csv`, `AN_05_populationen_je_probe.csv`, `AN_11_ilc_je_probe.csv`, `AN_14_abundanz_je_probe.csv`, `AN_15_kennwerte_je_probe.csv`, `AN_24_geschlecht_je_spender.csv`, `AN_24_je_probe.csv`, `SP_01_alle_tests.csv`, `SP_01_sensitivitaet_P1.csv`  
  *writes:* `SP_R01_alle_tests_R.csv`

**`SP_R09_check.R`** – Independent check of SP_09: FCS reading (flowCore), thresholds from unstained samples (99.5 %, scatter window), Inputs from SP_00 (stage nkt_spigelman_input). IE-TRM with the mixture thresholds of AN_24, positivity, aggregation and tests A/B/C; Spigelman from the xlsx (readxl). Compared with Python.  
  *stages:* `nkt_spigelman`, `nkt_spigelman_input`  
  *reference inputs:* `CLINICAL_XLSX`  
  *reads:* `AN_02_proben.csv`, `AN_04_paare.csv`, `AN_08_zellen_sublinie.csv.gz`, `AN_24_gmm_schwellen.csv`, `AN_24_je_probe.csv`, `SP_09_C_spigelman.csv`, `SP_09_je_probe.csv`

**`SP_R11_check.R`** – Independent check of SP_11: FCS reading (flowCore), IE-TRM with the mixture thresholds of AN_24, Inputs from SP_00 (stage nkt_spigelman_input). medians per sample and population, z-scores, tests Z2/Z3/Z4 and run diagnostics; Spigelman from the xlsx (readxl). Compared with Python.  
  *stages:* `nkt_spigelman`, `nkt_spigelman_input`  
  *reference inputs:* `CLINICAL_XLSX`, `NKT_SPECTRA_DIR`  
  *reads:* `AN_02_proben.csv`, `AN_04_paare.csv`, `AN_08_zellen_sublinie.csv.gz`, `AN_24_gmm_schwellen.csv`, `AN_24_je_probe.csv`, `SP_11_kennwerte_je_probe.csv`, `SP_11_nk_score_je_probe.csv`

**`SP_R14_check.R`** – Independent check of SP_14: FCS reading (flowCore), groups G1-G4/S_DP/S_94/Q1/Q2, inputs from SP_00; Spigelman from the xlsx (readxl). Tests B and C; compared with Python.  
  *stages:* `nkt_spigelman`, `nkt_spigelman_input`  
  *reference inputs:* `CLINICAL_XLSX`  
  *reads:* `AN_02_proben.csv`, `AN_04_paare.csv`, `AN_08_zellen_sublinie.csv.gz`, `AN_24_gmm_schwellen.csv`, `AN_24_je_probe.csv`, `SP_14_B_adenom_vs_normal.csv`, `SP_14_C_spigelman.csv`, `SP_14_je_probe.csv`

