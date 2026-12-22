# Software

Two computing environments were used. Cell-level results and statistics come from different environments, so both are listed.

* **Environment A** (macOS, arm64; R 4.6.0, Python 3.13.3): unmixing of both panels, gate import, artefact clusters, NK/T clustering, stage 1 and stage 2 clustering of the MAC reference runs.
* **Environment B** (Linux, x86_64; R 4.6.0, Python 3.13.3): projected MAC run (autofluorescence library, stage 1, projection), final NK/T sublineage assignment, IE-TRM thresholds, all reported group tests, figures and R checks.

Python package versions were identical in A and B. Versions come from environment snapshots; AutoSpectral versions were also written to the run logs.

## Unmixing

| Package | Version | Source | Licence | Cite |
|---|---|---|---|---|
| AutoSpectral | 1.8.7 | [DrCytometer/AutoSpectral](https://github.com/DrCytometer/AutoSpectral), commit `3043304bdcefa8b58f63af704784cd11ba3e3e12` | AGPL (>= 3) | Burton et al. 2025 (preprint) |
| AutoSpectralRcpp | 1.3.4 | [DrCytometer/AutoSpectralRcpp](https://github.com/DrCytometer/AutoSpectralRcpp), commit `9c239619808b7ff1ba0b4dc5dba6175fa29c40ec` | AGPL (>= 3) | package citation |

Neither version has a release tag, so install by commit:

```r
remotes::install_github("DrCytometer/AutoSpectral@3043304bdcefa8b58f63af704784cd11ba3e3e12", upgrade = "never", dependencies = FALSE)
remotes::install_github("DrCytometer/AutoSpectralRcpp@9c239619808b7ff1ba0b4dc5dba6175fa29c40ec", upgrade = "never", dependencies = FALSE)
```

`dependencies = FALSE` is needed because `remotes` stops at the entry `bioc::FlowSOM` in the package description; install the dependencies first (`environment/install_R_packages.R` does both).

**Code taken from AutoSpectral.** `04_mac/a_unmixing/autospectral_joint.py` is a Python translation of `unmix.autospectral.joint()` from AutoSpectral 1.8.0 with one change (numerator of the AF abundance: detector weight w
instead of w²). This file and the script that imports it (`ME_06_ws_hybrid.py`) are licensed under AGPL-3.0-or-later (text in `LICENSES/`); all other files of this repository are under the MIT licence.

## Python (A = B)

| Package | Version | Used for | Licence | Source |
|---|---|---|---|---|
| anndata | 0.13.4 | data container for FlowSOM/Scanpy | BSD-3-Clause | <https://github.com/scverse/anndata> |
| FlowIO | 1.4.0 | FCS reading/writing | BSD-3-Clause | <https://github.com/whitews/FlowIO> |
| FlowKit | 1.3.2 | FlowJo workspaces, biexponential transform | BSD-3-Clause | <https://github.com/whitews/FlowKit> |
| flowsom | 0.2.2 | NK/T clustering | GPL-3.0 | <https://github.com/saeyslab/FlowSOM_Python> |
| igraph | 1.0.0 | Leiden implementation that was executed | GPL-2.0-or-later | <https://github.com/igraph/python-igraph> |
| leidenalg | 0.12.0 | not needed (flavor="igraph") | GPL-3.0-or-later | <https://github.com/vtraag/leidenalg> |
| lxml | 6.1.3 | XML of FlowJo workspaces | BSD-3-Clause | <https://github.com/lxml/lxml> |
| matplotlib | 3.11.2 | figures | Matplotlib licence (PSF-based) | <https://github.com/matplotlib/matplotlib> |
| numpy | 2.5.3 | arrays, least squares | BSD-3-Clause (and bundled) | <https://github.com/numpy/numpy> |
| openpyxl | 3.1.5 | Excel files | MIT | <https://foss.heptapod.net/openpyxl/openpyxl> |
| pandas | 2.3.3 | tables | BSD-3-Clause | <https://github.com/pandas-dev/pandas> |
| pillow | 12.3.0 | images | MIT-CMU | <https://github.com/python-pillow/Pillow> |
| pyarrow | 25.0.1 | Parquet files | Apache-2.0 | <https://github.com/apache/arrow> |
| PyYAML | 6.0.3 | configuration | MIT | <https://github.com/yaml/pyyaml> |
| scanpy | 1.12.4 | PCA, neighbour graph, Leiden wrapper | BSD-3-Clause | <https://github.com/scverse/scanpy> |
| scikit-learn | 1.9.1 | k-means, Gaussian mixtures | BSD-3-Clause | <https://github.com/scikit-learn/scikit-learn> |
| scipy | 1.18.1 | tests, Ward linkage | BSD-3-Clause | <https://github.com/scipy/scipy> |
| umap-learn | 0.5.12 | UMAP (display only) | BSD-3-Clause | <https://github.com/lmcinnes/umap> |
| XlsxWriter | 3.2.9 | Excel files of the synthetic example | BSD-2-Clause | <https://github.com/jmcnamara/XlsxWriter> |

Leiden clustering calls `scanpy.tl.leiden(flavor="igraph")`. This runs the implementation in igraph, not the one in leidenalg.

## R

| Package | Version A | Version B | Used for | Licence | Source |
|---|---|---|---|---|---|
| flowCore | 2.23.4 | 2.24.0 | FCS I/O | Artistic-2.0 | <https://bioconductor.org/packages/flowCore> |
| flowWorkspace | 4.23.1 | 4.24.0 | workspace access | AGPL-3.0-only | <https://bioconductor.org/packages/flowWorkspace> |
| CytoML | 2.24.0 | 2.24.0 | FlowJo workspaces | AGPL-3.0-only | <https://bioconductor.org/packages/CytoML> |
| FlowSOM | 2.19.4 | 2.20.0 | MAC clustering (env A) | GPL (>= 2) | <https://bioconductor.org/packages/FlowSOM> |
| ConsensusClusterPlus | 1.75.0 | 1.76.0 | MAC metaclustering (env A) | GPL-2 | <https://bioconductor.org/packages/ConsensusClusterPlus> |
| Biobase | 2.71.0 | 2.72.0 | FCS annotation | Artistic-2.0 | <https://bioconductor.org/packages/Biobase> |
| sva | 3.60.0 | 3.60.0 | ComBat (called by cyCombine) | Artistic-2.0 | <https://bioconductor.org/packages/sva> |
| cyCombine | 0.3.0 | 0.3.0 | batch alignment | MIT | <https://github.com/biosurf/cyCombine> |
| kohonen | 3.0.13 | 3.0.13 | SOM (called by cyCombine) | GPL (>= 2) | <https://CRAN.R-project.org/package=kohonen> |
| FNN | 1.1.4.1 | 1.1.4.1 | k-NN projection of one run (env B) | GPL (>= 2) | <https://CRAN.R-project.org/package=FNN> |
| mclust | 6.1.3 | 6.1.3 | check of mixture thresholds | GPL (>= 2) | <https://CRAN.R-project.org/package=mclust> |
| rstatix | 0.7.3 | 1.1.0 | check of Dunn tests (env B) | GPL-2 | <https://CRAN.R-project.org/package=rstatix> |
| data.table | 1.18.2.1 | 1.18.6.1 | tables | MPL-2.0 | <https://CRAN.R-project.org/package=data.table> |
| R.utils | 2.13.0 | 2.13.0 | lets data.table read gz files | LGPL (>= 2.1) | <https://CRAN.R-project.org/package=R.utils> |
| dplyr | 1.2.1 | 1.2.1 | tables | MIT | <https://CRAN.R-project.org/package=dplyr> |
| tibble | 3.3.1 | 3.3.1 | input of cyCombine | MIT | <https://CRAN.R-project.org/package=tibble> |
| tidyselect | 1.2.1 | 1.2.1 | column selection with arrow | MIT | <https://CRAN.R-project.org/package=tidyselect> |
| arrow | 25.0.1 | not installed | Parquet (env A) | Apache-2.0 | <https://CRAN.R-project.org/package=arrow> |
| nanoparquet | not installed | 0.5.2 | Parquet (env B) | MIT | <https://CRAN.R-project.org/package=nanoparquet> |
| readxl | 1.4.5 | 1.5.0.1 | Excel | MIT | <https://CRAN.R-project.org/package=readxl> |
| tidyxl | 1.0.10 | 1.0.10 | Excel | MIT | <https://CRAN.R-project.org/package=tidyxl> |
| reticulate | 1.47.0 | 1.47.0 | reads Python outputs | Apache-2.0 | <https://CRAN.R-project.org/package=reticulate> |
| jsonlite | 2.0.0 | 2.0.0 | JSON | MIT | <https://CRAN.R-project.org/package=jsonlite> |
| xml2 | 1.5.2 | 1.6.0 (1.5.2 with AutoSpectral) | XML | MIT | <https://CRAN.R-project.org/package=xml2> |
| yaml | 2.3.12 | 2.3.12 | configuration | BSD-3-Clause | <https://CRAN.R-project.org/package=yaml> |
| cluster | 2.1.8.2 | 2.1.8.3 | loaded only | GPL (>= 2) | <https://CRAN.R-project.org/package=cluster> |

Version B matches Bioconductor release 3.23. Some version A packages are development snapshots that the 3.23 release does not provide. Commits of these versions:

| Package | Version | Commit |
|---|---|---|
| FlowSOM | 2.19.4 | `bioc/FlowSOM@b2d43e01f25ba49809672864b9ee1ab8c4ba7de9` |
| ConsensusClusterPlus | 1.75.0 | `bioc/ConsensusClusterPlus@2632db70ae22ac9d6532e39a84cb7e78b191516c` |
| flowWorkspace | 4.23.1 | `bioc/flowWorkspace@2783e5cecdda7ac3e7d4b80185245293e6d9d728` |
| Biobase | 2.71.0 | `bioc/Biobase@94f68abade0bdbde88c83e7c88ad292ffa3cd20b` |
| flowCore | 2.23.4 | commit not recorded |
| cyCombine | 0.3.0 | `biosurf/cyCombine@fcd42dbbe92bfa6bffa6094bf9b4de536e71c249` |

**Versions and platform.** The MAC stage 2 clustering (`MS_02`) was repeated in environment B with FlowSOM 2.19.4 / ConsensusClusterPlus 1.75.0 (commits above) and with the release versions 2.20.0 / 1.76.0: both gave the same cluster for every cell. The release versions can therefore be used. The *platform* does matter: the same code and seeds on macOS/arm64 and on Linux/x86_64 gave different FlowSOM nodes and differently numbered metaclusters (and other Leiden clusters in stage 1), because the input differs in the last floating-point digits. Cluster numbers in the decision files are valid only for the clustering they were made for (see `REPRODUCE.md`).

R 4.6.0 changed `wilcox.test()`: with n < 50 it now computes an exact conditional p value even with ties or zeros. The pipeline uses the normal approximation in these cases; the R checks therefore set `exact` explicitly (`fap_wilcox` in `common/fapcfg.R`).

## Other programs

| Program | Version | Used for |
|---|---|---|
| FlowJo (BD Life Sciences) | 10.10.0 (read from the saved workspaces) | manual gating |
| Sony ID7000 software | not recorded in the data files | acquisition; weighted least squares unmixing of the MAC panel |

Installation: `environment/README.md`. References: `REFERENCES.md` and `references.bib` (repository root).
