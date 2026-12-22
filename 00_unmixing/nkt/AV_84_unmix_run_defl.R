# AV_84 - unmix one NK/T run with AutoSpectral: spectra file as argument, autofluorescence (AF) library per sample, deflation of the AF library against
#   one or more markers (argument 5, e.g. TCRgd,Lineage,c-kit), optionally an AF library learned with other spectra (argument 6).
# Usage: Rscript AV_84_unmix_run_defl.R <spectra file> <name> <raw folder> <output folder> <deflation markers> [spectra for the AF library]
# Stained samples: AF library (get.af.spectra, som.dim 10, refine) from the COMPLETE paired unstained sample (E/D well <-> F well of the same column),
#   deflation, unmix.autospectral.rcpp(joint, cell.weight = TRUE, noise.floor 125). Unstained samples: only half B (odd events), with an AF library learned on half A (even events).
# Output: <output folder>/FCS/<name>/<file without " Raw">.fcs, FCS_ungefaerbt_B/<name>/..., AF/<name>/<well>_af.csv, AV_84_<name>.log
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "..", "common", "fapcfg.R"))
if (nzchar(Sys.getenv("FAP_R_LIB"))) .libPaths(c(Sys.getenv("FAP_R_LIB"), .libPaths()))  # optional library with AutoSpectral 1.8.7
suppressMessages({ library(AutoSpectral); library(AutoSpectralRcpp); library(flowCore); library(data.table) })
a <- commandArgs(TRUE); RAW <- a[3]; AUS <- a[4]
S <- as.matrix(fread(a[1]), rownames = 1); S <- S / apply(S, 1, max); NAME <- a[2]; DET <- colnames(S)
# argument 6: spectra used to learn the AF library (version V7_187_DT3: unmixed with V7, AF library learned with G2P2)
SA <- if (length(a) >= 6) { x <- as.matrix(fread(a[6]), rownames = 1); x <- x / apply(x, 1, max); x[rownames(S), DET] } else S
SC <- c("FSC-A", "FSC-H", "FSC-W", "SSC-A", "SSC-H", "SSC-W", "TIME")
for (d in c("FCS", "FCS_ungefaerbt_B", "AF")) dir.create(file.path(AUS, d, NAME), recursive = TRUE, showWarnings = FALSE)
LOG <- file(file.path(AUS, sprintf("AV_84_%s.log", NAME)), open = "at"); lg <- function(...) { s <- sprintf("%s %s", format(Sys.time(), "%H:%M:%S"), sprintf(...)); message(s); writeLines(s, LOG); flush(LOG) }
asp <- suppressWarnings(get.autospectral.param(cytometer = "id7000", figures = FALSE)); asp$af.channel <- "VCH7-A"; asp$worker.process.n <- 8L
lies <- function(f) exprs(read.FCS(f, transformation = FALSE, truncate_max_range = FALSE))
afb <- function(f) { A <- get.af.spectra(unstained.sample = f, asp = asp, spectra = SA, som.dim = 10, figures = FALSE, save = FALSE, refine = TRUE, plot.dir = tempdir(), table.dir = tempdir(), verbose = FALSE, parallel = TRUE, threads = 8L); if (is.list(A) && !is.matrix(A)) A <- A[[1]]; A[, DET, drop = FALSE] }
MKD <- strsplit(a[5], ",")[[1]]
defl <- function(A) { Sm <- S[MKD, , drop = FALSE]; B <- A %*% t(Sm) %*% solve(Sm %*% t(Sm)); A - B %*% Sm }
um <- function(Y, A) unmix.autospectral.rcpp(raw.data = Y, spectra = S, af.spectra = A, pipeline = "joint", cell.weight = TRUE, noise.floor = 125L, threads = 8L, parallel = TRUE, verbose = FALSE)
schreibe <- function(X, U, pfad) { M <- cbind(X[, SC], U); storage.mode(M) <- "double"; suppressWarnings(write.FCS(flowFrame(M), pfad)) }
lg("Start %s (spectra %s, Deflation %s, AF library learned with %s), AutoSpectral %s / Rcpp %s", NAME, a[1], a[5], if (length(a) >= 6) a[6] else a[1], packageVersion("AutoSpectral"), packageVersion("AutoSpectralRcpp"))
gef <- sort(list.files(RAW, "_stained_.* Raw\\.fcs$", full.names = TRUE))
for (fe in gef) {
  w <- substr(basename(fe), 1, 3); fu <- list.files(RAW, paste0("^F", substr(w, 2, 3), " .*_unstained_.* Raw\\.fcs$"), full.names = TRUE); stopifnot(length(fu) == 1)
  t0 <- Sys.time(); A <- defl(afb(fu))
  XU <- lies(fu); iA <- seq(2, nrow(XU), 2); iB <- seq(1, nrow(XU), 2)
  tmp <- file.path(tempdir(), paste0(w, "_A.fcs")); suppressWarnings(write.FCS(flowFrame(XU[iA, ]), tmp)); AA <- defl(afb(tmp))
  fwrite(data.table(af = seq_len(nrow(A)), A), file.path(AUS, "AF", NAME, paste0(w, "_af.csv")))
  X <- lies(fe); U <- um(X[, DET], A); schreibe(X, U, file.path(AUS, "FCS", NAME, sub(" Raw\\.fcs$", ".fcs", basename(fe))))
  UB <- um(XU[iB, DET], AA); schreibe(XU[iB, ], UB, file.path(AUS, "FCS_ungefaerbt_B", NAME, sub(" Raw\\.fcs$", ".fcs", basename(fu))))
  lg("%s ↔ %s: %d Events, AF-Bibliothek %d, AF-Median %.0f, %.0f s", w, substr(basename(fu), 1, 3), nrow(X), nrow(A), median(U[, "AF"]), as.numeric(difftime(Sys.time(), t0, units = "secs")))
}
lg("end %s", NAME); close(LOG)
