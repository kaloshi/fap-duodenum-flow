# ME_02 - AutoSpectral unmixing of one MAC run with a given set of reference spectra.
# Usage: Rscript ME_02_autospectral.R <run> <spectra.csv> <name> [wells, e.g. D01,D02]   -> versions <name>_WLS and <name>_AF
# Used twice: with name V3 (single-stain spectra) as basis of the gating version GATE2 (MB_03), and with name SL to obtain the autofluorescence (AF) library
# of each sample for the hybrid version (ME_06).
#   <name>_WLS: unmix.wls (noise floor 125), no AF correction.
#   <name>_AF : AF library get.af.spectra (som.dim 10, refine) and unmix.autospectral.rcpp (joint, cell.weight, noise floor 125).
# Stained samples: AF library from the complete paired unstained sample. Unstained samples: only odd events (half B) are unmixed, with an AF library
# learned on the even events (half A), so that half B can serve as negative control.
# Pairing: stained well D<nn> with unstained well F<nn>; stops if donor or tissue code in $CELLS differ.
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "..", "common", "fapcfg.R"))
if (nzchar(Sys.getenv("FAP_R_LIB"))) .libPaths(c(Sys.getenv("FAP_R_LIB"), .libPaths()))  # optional library with AutoSpectral 1.8.7
suppressMessages({ library(AutoSpectral); library(AutoSpectralRcpp); library(flowCore); library(data.table) })
V <- FAP_DATA
a <- commandArgs(TRUE); RUN <- a[1]; SPF <- a[2]; NAME <- a[3]; RAW <- file.path(V, paste0("MAC_Run_", RUN)); AUS <- file.path(V, paste0("MAC_Run_", RUN, "_entmischt"))
NUR <- if (length(a) >= 4) strsplit(a[4], ",")[[1]] else NULL
S <- as.matrix(fread(SPF), rownames = 1); S <- S / apply(S, 1, max); DET <- colnames(S)
SC <- c("FSC-A", "FSC-H", "FSC-W", "SSC-A", "SSC-H", "SSC-W", "TIME"); FAS <- paste0(NAME, c("_WLS", "_AF"))
for (d in c("FCS", "FCS_ungefaerbt_B", "AF")) for (f in FAS) dir.create(file.path(AUS, d, f), recursive = TRUE, showWarnings = FALSE)
LOG <- file(file.path(AUS, sprintf("ME_02_%s_Run%s.log", NAME, RUN)), open = "at"); lg <- function(...) { s <- sprintf("%s %s", format(Sys.time(), "%H:%M:%S"), sprintf(...)); message(s); writeLines(s, LOG); flush(LOG) }
asp <- suppressWarnings(get.autospectral.param(cytometer = "id7000", figures = FALSE)); asp$af.channel <- "VCH7-A"; asp$worker.process.n <- 8L
lies <- function(f) read.FCS(f, transformation = FALSE, truncate_max_range = FALSE)
afb <- function(f) { A <- get.af.spectra(unstained.sample = f, asp = asp, spectra = S, som.dim = 10, figures = FALSE, save = FALSE, refine = TRUE, plot.dir = tempdir(), table.dir = tempdir(), verbose = FALSE, parallel = TRUE, threads = 8L); if (is.list(A) && !is.matrix(A)) A <- A[[1]]; A[, DET, drop = FALSE] }
umaf <- function(Y, A) unmix.autospectral.rcpp(raw.data = Y, spectra = S, af.spectra = A, pipeline = "joint", cell.weight = TRUE, noise.floor = 125L, threads = 8L, parallel = TRUE, verbose = FALSE)
umw <- function(Y) unmix.wls(raw.data = Y, spectra = S, noise.floor = 125)
schreibe <- function(X, U, pfad) { if (file.exists(pfad)) stop("file exists: ", pfad); M <- cbind(X[, SC], U); storage.mode(M) <- "double"; suppressWarnings(write.FCS(flowFrame(M), pfad)) }
schluessel <- function(ff) { c <- keyword(ff)[["$CELLS"]]; m <- regmatches(c, regexec("ID ?([0-9]{4}).*?(Ad[01])", c))[[1]]; if (length(m) < 3) stop("donor/tissue code not readable: ", c); paste(m[2], m[3]) }
lg("start run %s, spectra %s (%d markers), AutoSpectral %s / Rcpp %s", RUN, SPF, nrow(S), packageVersion("AutoSpectral"), packageVersion("AutoSpectralRcpp"))
gef <- sort(list.files(RAW, "^D[0-9]{2} .* Raw\\.fcs$", full.names = TRUE))
if (!is.null(NUR)) gef <- gef[substr(basename(gef), 1, 3) %in% NUR]
for (fe in gef) {
  w <- substr(basename(fe), 1, 3); fu <- list.files(RAW, paste0("^F", substr(w, 2, 3), " .* Raw\\.fcs$"), full.names = TRUE); stopifnot(length(fu) == 1)
  FE <- lies(fe); FU <- lies(fu); if (schluessel(FE) != schluessel(FU)) stop("wrong pairing: ", basename(fe), " / ", basename(fu))
  t0 <- Sys.time(); X <- exprs(FE); XU <- exprs(FU); iA <- seq(2, nrow(XU), 2); iB <- seq(1, nrow(XU), 2)
  aus <- function(d, f, datei) file.path(AUS, d, f, sub(" Raw\\.fcs$", ".fcs", basename(datei)))
  schreibe(X, umw(X[, DET]), aus("FCS", FAS[1], fe)); schreibe(XU[iB, ], umw(XU[iB, DET]), aus("FCS_ungefaerbt_B", FAS[1], fu))
  A <- afb(fu); tmp <- file.path(tempdir(), paste0(w, "_A.fcs")); suppressWarnings(write.FCS(flowFrame(XU[iA, ]), tmp)); AA <- afb(tmp)
  fwrite(data.table(af = seq_len(nrow(A)), A), file.path(AUS, "AF", FAS[2], paste0(w, "_af.csv")))
  U <- umaf(X[, DET], A); schreibe(X, U, aus("FCS", FAS[2], fe))
  schreibe(XU[iB, ], umaf(XU[iB, DET], AA), aus("FCS_ungefaerbt_B", FAS[2], fu))
  lg("%s ↔ %s [%s]: %d / %d events, AF library %d, median AF %.0f, %.0f s", w, substr(basename(fu), 1, 3), schluessel(FE), nrow(X), nrow(XU), nrow(A), median(U[, "AF"]), as.numeric(difftime(Sys.time(), t0, units = "secs")))
}
lg("end run %s", RUN); close(LOG)
