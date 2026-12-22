# MS_R06 - independent R recalculation of the profile labels from the MS_05 assignment and the MS_00c values; compared with MS_06.
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R"))
suppressMessages({ library(data.table) })
setwd(fap_stage("mac_stage2_reference"))
D <- fap_parquet("MS_00c_eingang.parquet"); F <- fread("MS_05_fein.csv.gz"); stopifnot(all(F$ev == D$ev)); D[, fein := F$fein]
MK_B <- c("CD19","CD24","CD27","CD38","IgM","IgD","IgA","CD138","HLA-DR","CD11c","CXCR3","PD-L1")
MK_M <- c("CD14","CD16","CD11b","CD11c","CD33","CD64","CD68","CD163","CD206","VSIG4","CD1c","CD1a","CD141","BDCA2","CD123","HLA-DR","CD86")
AFS <- c("CD1c","CD206","AR","CD64","BDCA2","CD33","CD14")
prof <- function(k, mk) { m <- unique(c(mk, AFS)); d <- D[komp == k]; M <- d[, lapply(.SD, median), by = fein, .SDcols = paste0("as_", m)]; setnames(M, c("fein", m))
  Z <- copy(M); for (x in m) Z[[x]] <- (M[[x]] - mean(M[[x]])) / sd(M[[x]]); Z }
lb <- function(z) { h <- function(m) z[[m]] >= .5; n <- function(m) z[[m]] <= -.5
  if (z[["CD19"]] <= -1 && !h("CD38")) return("fraglich: CD19-negativ")
  if (h("CD38") && n("HLA-DR")) return(if (h("CD27")) "Plasmazelle (CD38++ CD27+ HLA-DR-)" else "Plasmazelle (CD38++ HLA-DR-)")
  if (h("CD38") && h("CD27")) return("Plasmablast (CD38++ CD27+ HLA-DR+)"); mem <- h("CD27")
  if (h("IgA") && !h("IgM")) { if (h("IgD")) return("B IgA+ IgD+ (widerspruechlich)"); return(if (mem) "B Gedaechtnis geswitcht IgA+" else "B doppelt negativ IgA+ (geswitcht, CD27-)") }
  sw <- !h("IgD"); if (!sw && !mem) return("B naiv (IgD+ CD27-)"); if (!sw && mem) return("B Gedaechtnis unswitched (IgD+ CD27+, MZ-artig)")
  if (sw && mem) return("B Gedaechtnis geswitcht"); "B doppelt negativ (IgD- CD27-)" }
lm <- function(z) { h <- function(m) z[[m]] >= .5
  if (z[["HLA-DR"]] <= -1) return("fraglich: HLA-DR-negativ"); if (h("CD123") && h("BDCA2")) return("pDC (CD123+)")
  if (h("CD141") && !h("CD1c") && !h("CD14") && !h("CD64")) return("cDC1 (CD141+)"); if (h("CD1c") && !h("CD14")) return("cDC2/DC3 (CD1c+)")
  if (h("CD16") && !h("CD14") && !h("CD64")) return("Monozyt nicht-klassisch (CD16+)"); reif <- h("CD206") || h("VSIG4")
  if (h("CD64") && reif) return("Makrophage reif (CD206+ oder VSIG4+)"); if (h("CD64") && h("CD14")) return("Monozyt/Makrophage frueh (CD14+ CD206-)")
  if (h("CD64")) return("Makrophage CD206- (weniger reif)"); "myeloid, nicht naeher bestimmbar" }
R <- rbindlist(lapply(list(list("B", MK_B, lb), list("Myeloid", MK_M, lm)), function(a) { Z <- prof(a[[1]], a[[2]])
  Z[, .(fein, subset_R = vapply(seq_len(.N), function(i) { z <- as.list(Z[i]); s <- a[[3]](z); af <- sum(sapply(AFS, function(x) z[[x]] >= .5)) >= 4 && z[["HLA-DR"]] <= -.5; if (af) paste("AF-verdaechtig", s) else s }, ""))] }))
P <- fread("MS_06_feincluster_labels.csv"); M <- merge(P[, .(fein, subset)], R, by = "fein")
cat(sprintf("Labels Python = R: %d/%d fine clusters\n", sum(M$subset == M$subset_R), nrow(M))); if (any(M$subset != M$subset_R)) print(M[subset != subset_R])
Z <- fread("MS_06_je_probe.csv"); C <- fread("MS_06_zellen.csv.gz"); RR <- C[, .(n_gew_R = sum(gewicht)), by = .(probe, subset)]; X <- merge(Z[, .(n_gew = sum(n_gew)), by = .(probe, subset)], RR, by = c("probe", "subset"))
cat(sprintf("counts per sample × subset: %d rows, max |Δ| %.2e\n", nrow(X), max(abs(X$n_gew - X$n_gew_R))))
fap_rows("fine clusters", nrow(P), nrow(M)); fap_ok("labels", all(M$subset == M$subset_R)); fap_same("counts", X$n_gew, X$n_gew_R, 1e-6)
fap_finish()
