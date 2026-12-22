# CL_R01 - independent check (R/flowCore) of CL_01: manual gate from the CytoML reading (GS_R01_mitglied), own feature calculation,
# assignment to the nearest centre (CL_01_zentren_roh and scaling), own cluster metrics and artefact rule; compared with Python per event and per cluster.
suppressMessages({ library(flowCore); library(data.table); library(reticulate) })
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R")); H <- fap_stage("nkt_artefacts"); V <- FAP_DATA; G <- fap_stage("nkt_gating")
setwd(fap_stage("nkt_artefacts"))
np <- import("numpy")
MK <- fread(file.path(fap_ref("NKT_SPECTRA_DIR"), "G2P2.csv"))[[1]]
SK <- fread(file.path(H, "CL_01_skalierung.csv")); CR <- as.matrix(fread(file.path(H, "CL_01_zentren_roh.csv"))[, -1])
Cz <- sweep(sweep(CR, 2, SK$mu), 2, SK$sd, "/")
lies <- function(f) exprs(read.FCS(f, transformation = FALSE, truncate_max_range = FALSE))
alle <- list(); vgl <- list()
for (f in sort(list.files(file.path(G, "GS_R01_mitglied"), "\\.txt$", full.names = TRUE))) {
  run <- as.integer(sub("^Run(\\d)_.*", "\\1", basename(f))); w <- sub("^Run\\d_(E\\d\\d)\\.txt$", "\\1", basename(f))
  idx <- as.integer(readLines(f)) + 1L; if (length(idx) < 50) next
  X <- lies(list.files(file.path(V, sprintf("NK_Run_%d_entmischt", run), "FCS", "FINAL"), paste0("^", w, " "), full.names = TRUE))[idx, , drop = FALSE]
  A <- asinh(X[, MK] / 6000)
  Z <- cbind(A, AF = asinh(X[, "AF"] / 6000), log10(pmax(X[, c("FSC-A", "SSC-A")], 1)))
  Zs <- sweep(sweep(Z, 2, SK$mu), 2, SK$sd, "/")
  d <- outer(rowSums(Zs^2), rep(1, nrow(Cz))) - 2 * Zs %*% t(Cz) + outer(rep(1, nrow(Zs)), rowSums(Cz^2))
  cl <- max.col(-d, ties.method = "first") - 1L
  t <- A[, "CD3"] > 2; if (sum(t) < 20) t <- rep(TRUE, nrow(A))
  alle[[length(alle) + 1]] <- data.table(run = run, well = w, ev = idx - 1L, cl = cl, c45 = X[, "CD45"] / median(X[t, "CD45"]),
                                         afr = X[, "AF"] / median(X[t, "AF"]), neg3 = rowSums(A < -1) >= 3)
  py <- np$load(file.path(H, "CL_01_mitglied", sprintf("Run%d_%s.npy", run, w))); py <- data.table(ev = as.integer(py[, 1]), cl_py = as.integer(py[, 2]))
  m <- merge(alle[[length(alle)]][, .(ev, cl)], py, by = "ev")
  vgl[[length(vgl) + 1]] <- data.table(run = run, well = w, n_r = length(idx), n_py = nrow(py), gemeinsam = nrow(m), gleich = sum(m$cl == m$cl_py))
}
E <- rbindlist(alle); Vg <- rbindlist(vgl)
B <- E[, .(n = .N, cd45_rel = median(c45), af_rel = median(afr), neg3_pct = 100 * mean(neg3)), by = cl][order(cl)]
B[, artefakt := neg3_pct >= 20 | (cd45_rel < 0.35 & af_rel > 3) | cd45_rel < 0.2]  # CD45 rule
P <- fread(file.path(H, "CL_01_cluster.csv"))
M <- merge(B, P[, .(cluster, n_py = n, cd45_py = cd45_rel, af_py = af_rel, neg3_py = neg3_pct, art_py = artefakt)], by.x = "cl", by.y = "cluster")
cat(sprintf("events: R %d, Python %d, shared %d; Cluster equal: %.4f %%\n", sum(Vg$n_r), sum(Vg$n_py), sum(Vg$gemeinsam), 100 * sum(Vg$gleich) / sum(Vg$gemeinsam)))
cat(sprintf("artefact clusters R: %s\nartefact clusters Py: %s\nequal: %s\n", paste(B[artefakt == TRUE, cl], collapse = " "), paste(P[artefakt == TRUE, cluster], collapse = " "),
            identical(sort(B[artefakt == TRUE, cl]), sort(P[artefakt == TRUE, cluster]))))
cat(sprintf("max |Δ| per cluster: CD45_rel %.3f, AF_rel %.3f, neg3 %.2f percentage points\n", max(abs(M$cd45_rel - M$cd45_py)), max(abs(M$af_rel - M$af_py)), max(abs(M$neg3_pct - M$neg3_py))))
fwrite(Vg, file.path(H, "CL_R01_abgleich_je_probe.csv"))
# events from the second gate reading (CytoML) differ at the borders; the cluster of a common event and the list of artefact clusters must agree
fap_ok("common events at least 99 %", sum(Vg$gemeinsam) >= 0.99 * max(sum(Vg$n_r), sum(Vg$n_py))); fap_ok("cluster of common events", sum(Vg$gleich) >= 0.9999 * sum(Vg$gemeinsam) && sum(Vg$gemeinsam) > 0)
fap_rows("clusters", nrow(P), nrow(M)); fap_ok("artefact clusters", identical(sort(B[artefakt == TRUE, cl]), sort(P[artefakt == TRUE, cluster])))
fap_same("CD45 relative to T cells", M$cd45_rel, M$cd45_py, 0.05); fap_same("AF relative to T cells (relative difference)", M$af_rel / pmax(M$af_py, 1), M$af_py / pmax(M$af_py, 1), 0.05); fap_same("strongly negative markers (percentage points)", M$neg3_pct, M$neg3_py, 1)
fap_finish()
