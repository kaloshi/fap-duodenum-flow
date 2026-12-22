# fap-duodenum-flow

Analysis code for spectral flow cytometry of **paired duodenal samples (adenoma, Ad1, and normal mucosa, Ad0, of the same patient) in familial adenomatous
polyposis**, measured on a Sony ID7000 with two panels:

* **NK/T panel**: T cells, NK cells, innate lymphoid cells (ILC), tissue-resident memory T cells (Trm), intraepithelial-like CD8 Trm (IE-TRM);
* **MAC panel**: myeloid cells, B cells, plasma cells.

The thesis based on this analysis calls the MAC panel **MYE/LYM panel** and normal mucosa (Ad0) **non-adenoma**. Code, folders and tables keep the shorter names
([`docs/GLOSSARY.md`](docs/GLOSSARY.md#names-in-the-thesis)).

The repository contains **code, method settings and documentation only**. It contains no measured data, no results, no figures, no sample sheets, no sample or
donor codes and no clinical data. These are read from local files.

## What you can do with it

| Goal | Start here |
|---|---|
| Check that the software works on your computer (random data, no measurements needed) | [`examples/synthetic/`](examples/synthetic/README.md) |
| Analyse your own data with the same design | [`docs/REPRODUCE.md`](docs/REPRODUCE.md), sections 1–4 |
| Repeat the original analysis from the original raw FCS files (needs these files and the reproduction package, both only from the working group) | [`docs/REPRODUCE.md`](docs/REPRODUCE.md), section 5 |
| Understand the methods, the order of steps and the reasons | [`docs/PIPELINE.md`](docs/PIPELINE.md) |
| Find the script behind a figure or table of the thesis | [`docs/FIGURES_TABLES.md`](docs/FIGURES_TABLES.md) |
| Look up one script (purpose, inputs, outputs) | [`docs/SCRIPTS.md`](docs/SCRIPTS.md) |
| Translate German column names and labels | [`docs/GLOSSARY.md`](docs/GLOSSARY.md) |
| Software versions and licences, literature | [`docs/SOFTWARE.md`](docs/SOFTWARE.md), [`docs/REFERENCES.md`](docs/REFERENCES.md), `references.bib` |

## Quick start

```bash
mamba env create -f environment/python-environment.yml         # Python 3.13.3, exact package versions
mamba env create -f environment/r-environment.yml              # R 4.6.0
mamba run -n fap-duodenum-flow-r Rscript environment/install_R_packages.R

export FAP_PYTHON=<python of the first environment>  RETICULATE_PYTHON=$FAP_PYTHON
export PATH=<bin folder of the second environment>:$PATH
bash examples/synthetic/run_smoke_test.sh /path/to/empty/folder
```

## Layout

```
common/                   configuration interface (fapcfg.py, fapcfg.R), figure style, display names, FlowJo gate reader
config/                   method settings (used as they are) and templates for local files (invented values)
00_unmixing/              NK/T unmixing with AutoSpectral, channel choice, FlowJo copies; interactive residual-spillover page
01_gating_artefacts/      reads the manual FlowJo gates; artefact clusters
02_nkt_analysis/          NK/T: clustering, populations, sublineages, ILC, IE-TRM (a_), B-like cells (b_), final readouts and tests (c_)
03_nkt_spigelman/         NK/T readouts and Spigelman parameters (exploratory)
04_mac/                   MAC panel from unmixing to statistics; run_mac.sh with sections
05_spigelman_groups/      Spigelman group (0-II, III-IV) x tissue, both panels
06_figures_tables/        figures, workbooks, tables
07_additional_analyses/   four groups, gate sensitivity, age, CD45RA state, gate composition, dead-cell fraction, heat map,
                          T-cell lineages as % of T cells, follicle criterion, MAC without follicle-suspect samples, balance between runs, gating examples
tests/                    independent re-calculation in R of the Python steps
examples/synthetic/       generator of random test data and technical test of the whole chain
environment/              environments with exact versions
tools/check_public.py     scan before publication (data files, codes, paths, names, result numbers)
tools/reproduction_package.py   collects, checks and compares everything needed besides the raw FCS files to repeat the original analysis
reproduce_original.sh     original analysis from the raw FCS files to the comparison with the expected tables
LICENSES/                 licence text for the two files that are not under MIT (see below)
run_statistics.sh         all statistics, figures and tables from existing cell-level results
```

Script names start with a short code (e.g. `AN_08`), which is also the start of the names of all files the script writes. Checks in R have an `R` in the
code (`AN_R08` checks `AN_08`).

## Configuration

Scripts contain no paths, sample codes or cohort numbers. Everything local comes from environment variables and YAML files:

1. `config/paths.example.env` → `config/paths.env`: folders, reference files, FlowJo workspaces. Load with `set -a; source config/paths.env; set +a`.
2. `config/cohort.example.yml` → `config/cohort.yml`: runs, excluded patients, donor and tissue assignments that replace those in the file names, samples with a staining artefact.
3. `config/decisions_example/` → `config/decisions/`: analyst decisions on clusters of the MAC panel, and `figure_panels.yml`, the selection of single readouts shown in figures.
4. `config/clinical_sources.example.yml` → `config/clinical_sources.yml`: tables with the sex of the donors.

The filled-in files identify samples. They are listed in `.gitignore`; never publish them. Method settings that belong to the analysis itself are part of the
repository: `config/settings.yml`, `config/nkt_channel_rules.yml` and the two residual-spillover matrices.

## Principles

* One value per patient and tissue is the unit of analysis. Adenoma and normal mucosa of one patient are compared as a pair.
* Clustering is the main analysis. Gates with fixed thresholds (`AN_05`) are a rule-based check of it that does not use clusters; they belong to the supplement.
* Dead cells of the MAC panel are excluded as whole clusters, and T-cell sublineages are formed with thresholds within the clustered lineages. The reasons are given in
  [`docs/PIPELINE.md`](docs/PIPELINE.md#why-it-is-done-this-way).
* Not measured or not evaluable is missing (NA), never zero. The one known exception and the switch that removes it are described in
  [`docs/PIPELINE.md`](docs/PIPELINE.md#known-limitations).
* Test results are calculated twice, in Python and independently in R. Exceptions: the figures, and the expression heat map `ADD_07`, which is checked against
  `SP_11` only.
* Manual steps are named as such, and their result (gates, matrices, decisions) is stored in files, so that everything after them can be repeated.

## Data availability

The original data and all files derived from individual samples are not public and not part of this repository. With the repository alone, the code can be checked and the workflow can be run
with the synthetic example data (all steps after unmixing and gating).

Whoever receives the original raw FCS files from the working group also receives the **reproduction package** (manual gates, reference spectra, thresholds, analyst decisions, cohort file,
stored MAC clusters, expected tables). With both, the original analysis can be repeated and compared table by table with one command (`reproduce_original.sh`,
[`docs/REPRODUCE.md`](docs/REPRODUCE.md), section 5). The raw files alone are not enough, because manual gates and analyst decisions cannot be derived from them.

## Citation, authorship, licence

Please cite this repository (`CITATION.cff`) and the methods it uses ([`docs/REFERENCES.md`](docs/REFERENCES.md)). Author: Benjamin Krämer.
Claude Opus 5.5 (Anthropic) was used to draft and correct code and to assist with running and monitoring it. The author decided on the analysis and is responsible for it.

The repository contains files under two licences:

* **MIT** (`LICENSE`): all files except the two named below.
* **AGPL-3.0-or-later** (`LICENSES/AGPL-3.0-or-later.txt`): `04_mac/a_unmixing/autospectral_joint.py`, a modified Python translation of code from
  [AutoSpectral](https://github.com/DrCytometer/AutoSpectral) (Oliver Burton, Adrian Liston, Nathan Laniewski), and `04_mac/a_unmixing/ME_06_ws_hybrid.py`, which imports it.

The MIT licence is compatible with the AGPL. Whoever passes on or offers over a network a program that contains one of the two AGPL files must observe the terms of the AGPL for that program as a whole.
The MIT files can be used without them under the MIT licence alone.

The packages called by the scripts are not included and keep their own licences, some of them GPL or AGPL ([`docs/SOFTWARE.md`](docs/SOFTWARE.md)); these licences
also have to be observed when the scripts are passed on together with the packages. FlowJo and the ID7000 software are commercial products and are not included; product names are trademarks of their owners.
The software is provided for research, without warranty, and is not intended for diagnostic use.
