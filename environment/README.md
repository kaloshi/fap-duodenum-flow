# Environments

| File | Content |
|---|---|
| `python-environment.yml` | Python 3.13.3 with `python_requirements_full.txt` |
| `python_requirements_full.txt` | all Python packages incl. dependencies, exact versions (Linux x86_64); this list is installed |
| `python_requirements.txt` | the directly used packages only, for information |
| `r-environment.yml` | R 4.6.0, compilers and system libraries |
| `install_R_packages.R` | R packages, built from source: Bioconductor 3.23, CRAN versions, GitHub commits (AutoSpectral has no release tag for the version used) |
| `R_packages_tested.txt` | all R packages of the tested installation, for information |

`mamba` can be replaced by `conda` or `micromamba`.

```bash
mamba env create -f environment/python-environment.yml
mamba env create -f environment/r-environment.yml
mamba run -n fap-duodenum-flow-r Rscript environment/install_R_packages.R
```

The R installation takes about 20 minutes (Linux x86_64, 4 parallel jobs; `FAP_INSTALL_CPUS` changes the number). It prints a table of all packages and ends with exit status 1 if one is missing,
cannot be loaded or has another version than recorded. No GitHub account is needed. The script was tested on Linux only. Indirect dependencies are installed in
their current version; a later release of one of them can therefore break the build. The versions of the tested installation are listed in `R_packages_tested.txt`. Three notes for other ways of installation:

* RProtoBufLib (needed by flowCore) contains an old libtool that does not link with gcc 15 (undefined reference to `__TMC_END__`). The script repairs the generated libtool file during the build.
* BH (Boost header files) is needed in two versions: the current one for BiocParallel (needed by sva), 1.90.0-1 for cytolib 2.24.0 (needed by flowCore). The script installs
  sva first and then changes BH.
* `remotes::install_github()` stops at the entry `bioc::FlowSOM` of AutoSpectral unless `dependencies = FALSE` is given.

Set `FAP_PYTHON` to the interpreter of the first environment and put `Rscript` of the second environment on the `PATH`. For the R checks that read NumPy
files, set `RETICULATE_PYTHON` to the same interpreter. If AutoSpectral is installed in a separate library, give its folder in `FAP_R_LIB`.
FlowJo (10.10) is needed for the manual gates, the ID7000 software for the instrument export of the MAC panel. Figures use the font Arial if it is
installed (otherwise DejaVu Sans). Memory: up to 16 GB; all steps ran with this limit.
