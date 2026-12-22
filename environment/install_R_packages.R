# Installs the R packages used by the pipeline (versions of environment B in docs/SOFTWARE.md): Rscript environment/install_R_packages.R [library folder]
# Bioconductor 3.23 (R 4.6). The CRAN packages listed here are installed in the recorded version, GitHub packages by commit, indirect dependencies in the current
# version. Everything is built from source.
# Ends with exit status 1 if a package is missing or a CRAN/GitHub package has another version. FAP_INSTALL_CPUS = parallel jobs (default 4).
if (getRversion() < "4.6.0" || getRversion() >= "4.7.0") stop("R 4.6 is required (Bioconductor 3.23)")
a <- commandArgs(TRUE); if (length(a)) { dir.create(a[1], recursive = TRUE, showWarnings = FALSE); .libPaths(c(a[1], .libPaths())) }
J <- as.integer(Sys.getenv("FAP_INSTALL_CPUS", "4")); options(repos = c(CRAN = "https://cloud.r-project.org"), Ncpus = J, timeout = 1200); Sys.setenv(MAKEFLAGS = paste0("-j", J))
for (p in c("remotes", "BiocManager")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
if (BiocManager::version() != "3.23") BiocManager::install(version = "3.23", ask = FALSE, update = FALSE)
CRAN <- c(R.utils = "2.13.0", kohonen = "3.0.13", FNN = "1.1.4.1", mclust = "6.1.3", rstatix = "1.1.0", data.table = "1.18.6.1", dplyr = "1.2.1", tibble = "3.3.1", nanoparquet = "0.5.2",
          readxl = "1.5.0.1", tidyxl = "1.0.10", reticulate = "1.47.0", jsonlite = "2.0.0", xml2 = "1.6.0", yaml = "2.3.12", cluster = "2.1.8.3")
BIOC <- c(flowCore = "2.24.0", flowWorkspace = "4.24.0", CytoML = "2.24.0", FlowSOM = "2.20.0", ConsensusClusterPlus = "1.76.0", Biobase = "2.72.0", sva = "3.60.0")
GITHUB <- c(cyCombine = "biosurf/cyCombine@fcd42dbbe92bfa6bffa6094bf9b4de536e71c249",
            AutoSpectral = "DrCytometer/AutoSpectral@3043304bdcefa8b58f63af704784cd11ba3e3e12",          # 1.8.7
            AutoSpectralRcpp = "DrCytometer/AutoSpectralRcpp@9c239619808b7ff1ba0b4dc5dba6175fa29c40ec")  # 1.3.4
GHVER <- c(cyCombine = "0.3.0", AutoSpectral = "1.8.7", AutoSpectralRcpp = "1.3.4")
# dependencies = FALSE for GitHub: the "Remotes: bioc::FlowSOM" entry of AutoSpectral stops remotes::install_github(); its dependencies are installed here first
DEPS <- c("MASS", "ggplot2", "scattermore", "tripack", "lifecycle", "parallelly", "RhpcBLASctl", "ragg", "cowplot", "viridisLite", "hexbin", "isoband", "Rcpp", "RcppArmadillo",
          "magrittr", "stringr", "purrr", "readr", "outliers", "Matrix", "knitr", "tidyselect")
ver <- function(p) { f <- suppressWarnings(tryCatch(utils::packageDescription(p, fields = "Version"), error = function(e) NA)); if (is.na(f)) "missing" else f }
versuch <- function(x) tryCatch(x, error = function(e) message("INSTALLATION ERROR: ", conditionMessage(e)))   # continue; the table at the end decides
for (p in names(CRAN)) if (ver(p) != CRAN[[p]]) versuch(remotes::install_version(p, CRAN[[p]], upgrade = "never"))
for (p in DEPS) if (ver(p) == "missing") versuch(install.packages(p))
# BH (Boost header files) is needed in two versions, one after the other: BiocParallel (needed by sva) requires the current one; cytolib 2.24.0 (needed by flowCore)
# contains source files of an older Boost.Filesystem and does not compile with BH 1.93.0. Nothing needs BH after the compilation.
if (ver("sva") == "missing") { versuch(install.packages("BH")); versuch(BiocManager::install("sva", ask = FALSE, update = FALSE)) }
if (ver("BH") != "1.90.0-1") versuch(remotes::install_version("BH", "1.90.0-1", upgrade = "never"))
# RProtoBufLib (needed by flowCore) contains protobuf 3.8.0. Its old libtool misreads the output of gcc 15 and writes empty "-L" entries, so that linking stops with an
# undefined reference to __TMC_END__. The entries are removed from the generated libtool script during the build; the source code is not changed.
if (ver("RProtoBufLib") == "missing" && .Platform$OS.type == "unix") versuch({
  tmp <- tempfile("rpb"); dir.create(tmp); untar(download.packages("RProtoBufLib", destdir = tmp, type = "source", repos = BiocManager::repositories())[1, 2], exdir = tmp)
  cfg <- file.path(tmp, "RProtoBufLib", "configure"); z <- readLines(cfg); i <- grep("^\\./configure --enable-static=no", z); stopifnot(length(i) == 1)
  writeLines(append(z, "sed -i.orig -E -e ':a' -e '/^(pre|post)deps=/s/ -L( |\")/\\1/' -e 'ta' libtool", after = i), cfg)
  install.packages(file.path(tmp, "RProtoBufLib"), repos = NULL, type = "source") })
for (p in names(BIOC)) if (ver(p) == "missing") versuch(BiocManager::install(p, ask = FALSE, update = FALSE))
# auth_token = NULL: public repositories, no stored GitHub credentials are read or sent
for (p in names(GITHUB)) if (ver(p) != GHVER[[p]]) versuch(remotes::install_github(GITHUB[[p]], upgrade = "never", dependencies = FALSE, auth_token = NULL))
soll <- c(BIOC, CRAN, GHVER); ist <- vapply(names(soll), ver, "")
laedt <- vapply(names(soll), function(p) ist[[p]] != "missing" && system2(file.path(R.home("bin"), "Rscript"), c("-e", shQuote(sprintf(
  ".libPaths(c(%s)); suppressMessages(library(%s))", paste0("'", .libPaths(), "'", collapse = ","), p))), stdout = FALSE, stderr = FALSE) == 0, NA)
print(data.frame(package = names(soll), expected = unname(soll), installed = unname(ist), same = unname(soll == ist), loads = unname(laedt)), row.names = FALSE)
fest <- names(soll) %in% c(names(CRAN), names(GITHUB)); schlecht <- names(soll)[ist == "missing" | !laedt | (fest & soll != ist)]
if (any(!fest & soll != ist)) cat("Note: Bioconductor packages with another version than recorded:", paste(names(soll)[!fest & soll != ist], collapse = ", "), "\n")
if (length(schlecht)) { cat("INSTALLATION INCOMPLETE:", paste(schlecht, collapse = ", "), "\n"); quit(status = 1) }
cat("ALL PACKAGES INSTALLED\n")
