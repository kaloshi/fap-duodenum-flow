# ME_06a - AF library from half A (even events) of the unstained raw files, SL spectra; used only to unmix half B of the unstained samples.
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "..", "common", "fapcfg.R"))
if (nzchar(Sys.getenv("FAP_R_LIB"))) .libPaths(c(Sys.getenv("FAP_R_LIB"), .libPaths()))  # optional library with AutoSpectral 1.8.7
suppressMessages({ library(AutoSpectral); library(flowCore); library(data.table) })
V <- FAP_DATA
S <- as.matrix(fread(fap_ref("MAC_SPECTRA_SL")), rownames = 1); S <- S / apply(S, 1, max); DET <- colnames(S)
asp <- suppressWarnings(get.autospectral.param(cytometer = "id7000", figures = FALSE)); asp$af.channel <- "VCH7-A"; asp$worker.process.n <- 8L
afb <- function(f) { A <- get.af.spectra(unstained.sample = f, asp = asp, spectra = S, som.dim = 10, figures = FALSE, save = FALSE, refine = TRUE, plot.dir = tempdir(), table.dir = tempdir(), verbose = FALSE, parallel = TRUE, threads = 8L); if (is.list(A) && !is.matrix(A)) A <- A[[1]]; A[, DET, drop = FALSE] }
for (r in fap_runs("mac")) {
  od <- file.path(V, sprintf("MAC_Run_%d_entmischt/AF/SL_AF_haelfteA", r)); dir.create(od, showWarnings = FALSE)
  for (fu in sort(list.files(file.path(V, sprintf("MAC_Run_%d", r)), "^F[0-9]{2} .* Raw\\.fcs$", full.names = TRUE))) {
    w <- substr(basename(fu), 1, 3); aus <- file.path(od, paste0(w, "_af_A.csv")); if (file.exists(aus)) next
    XU <- exprs(read.FCS(fu, transformation = FALSE, truncate_max_range = FALSE)); iA <- seq(2, nrow(XU), 2)
    tmp <- file.path(tempdir(), paste0(w, "_A.fcs")); suppressWarnings(write.FCS(flowFrame(XU[iA, ]), tmp))
    AA <- afb(tmp); fwrite(data.table(af = seq_len(nrow(AA)), AA), aus); cat(sprintf("Run %d %s: AF library half A %d\n", r, w, nrow(AA)))
  }
}
cat("DONE\n")
