# AN_R05 - independent check (R/flowCore) of AN_04 and AN_05:
# (1) cluster fractions counted from AN_03_zuordnung, paired Wilcoxon and BH per level -> compared with AN_04_ad0_ad1_cluster.csv
# (2) threshold populations with an own gate reading (CytoML, GS_R01), artefact flags of CL_01, Lin- and CD3 threshold -> compared with AN_05
suppressMessages({ library(flowCore); library(data.table); library(reticulate) })
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R")); H <- fap_stage("nkt_analysis"); V <- FAP_DATA
setwd(fap_stage("nkt_analysis"))
np <- import("numpy"); CY <- fread(fap_ref("NKT_THRESHOLDS")); S5 <- setNames(CY$schwelle, CY$marker)
P <- fread(file.path(H, "AN_02_proben.csv"), colClasses = list(character = "spender")); PA <- fread(file.path(H, "AN_04_paare.csv"))
bh <- function(p) p.adjust(p, "BH")
# (1) Cluster
Z <- fread(file.path(H, "AN_03_zuordnung.csv.gz")); C <- dcast(Z[, .N, by = .(probe, meta)], probe ~ meta, value.var = "N", fill = 0)
Py <- fread(file.path(H, "AN_04_ad0_ad1_cluster.csv")); erg1 <- list()
for (cl in Py$cluster) {
  eb <- substr(cl, 1, 1); spalten <- grep(paste0("^", eb), names(C), value = TRUE)
  ant <- 100 * C[[cl]] / rowSums(C[, ..spalten]); names(ant) <- C$probe
  a <- ant[PA$ad0]; b <- ant[PA$ad1]
  erg1[[cl]] <- data.table(cluster = cl, ebene = eb, median_ad0 = median(a), median_ad1 = median(b), p = fap_wilcox(b, a))
}
E1 <- rbindlist(erg1); E1[, q := bh(p), by = ebene]; M1 <- merge(E1, Py, by = "cluster", suffixes = c("_R", "_Py"))
cat(sprintf("(1) Cluster: %d tested; max |Δ Median| %.2e; max |Δp| %.2e; max |Δq| %.2e; same significance (q<0.05): %s\n", nrow(M1),
            max(abs(c(M1$median_ad0_R - M1$median_ad0_Py, M1$median_ad1_R - M1$median_ad1_Py))), max(abs(M1$p_R - M1$p_Py)), max(abs(M1$q - M1$q_bh)), all((M1$q < .05) == (M1$q_bh < .05))))
# (2) threshold populations with an own gate reading
lies <- function(f) exprs(read.FCS(f, transformation = FALSE, truncate_max_range = FALSE))
erg2 <- list(); nab <- 0
for (i in seq_len(nrow(P))) {
  p <- P[i]; gi <- as.integer(readLines(file.path(fap_stage("nkt_gating"), "GS_R01_mitglied", sprintf("Run%d_%s.txt", p$run, p$well)))) + 1L
  X <- lies(list.files(file.path(V, sprintf("NK_Run_%d_entmischt", p$run), "FCS", "FINAL_K"), paste0("^", p$well, " "), full.names = TRUE))
  ca <- np$load(file.path(fap_stage("nkt_artefacts"), "CL_01_mitglied", sprintf("Run%d_%s.npy", p$run, p$well))); art <- rep(FALSE, nrow(X)); art[as.integer(ca[ca[, 3] == 1, 1]) + 1L] <- TRUE
  mg <- seq_len(nrow(X)) %in% gi; A <- asinh(X[, 8:41] / 6000); sel <- mg & !art & A[, "Lineage"] <= 1
  A <- A[sel, , drop = FALSE]; ps <- function(m) A[, m] > S5[[m]]; t <- ps("CD3")
  pop <- list(T_CD4 = ps("CD4") & !ps("CD8a"), T_CD8 = ps("CD8a") & !ps("CD4"), T_gd = ps("TCRgd"),
              T_CD8_TRM_CD69_CD103 = ps("CD8a") & !ps("CD4") & ps("CD69") & ps("CD103"), T_CD4_TRM_CD69_CD103 = ps("CD4") & !ps("CD8a") & ps("CD69") & ps("CD103"),
              T_CD8_CD94 = ps("CD8a") & ps("CD94"), T_CD56 = ps("CD56"), N_CD69_CD103 = ps("CD69") & ps("CD103"), N_NK_CD56_oder_CD94 = ps("CD56") | ps("CD94"),
              N_ILC3_ckit_NKp44 = ps("c-kit") & ps("NKp44"), N_ILC2_CRTH2 = ps("CRTH2"))
  r <- data.table(probe = p$probe, n_R = sum(sel))
  for (nm in names(pop)) { basis <- if (startsWith(nm, "T")) t else !t; r[[nm]] <- 100 * sum(pop[[nm]] & basis) / sum(basis) }
  erg2[[i]] <- r
}
R2 <- rbindlist(erg2); Py2 <- fread(file.path(H, "AN_05_populationen_je_probe.csv")); Pp <- fread(file.path(H, "AN_05_ad0_ad1_populationen.csv"))
cat(sprintf("(2) cells per sample R (CytoML-Gate) vs Python (FlowKit): max rel. deviation %.4f\n", max(abs(R2$n_R - Py2$n[match(R2$probe, Py2$probe)]) / Py2$n[match(R2$probe, Py2$probe)])))
st <- rbindlist(lapply(Pp$population, function(nm) { v <- setNames(R2[[nm]], R2$probe); a <- v[PA$ad0]; b <- v[PA$ad1]
  data.table(population = nm, median_ad0_R = median(a), median_ad1_R = median(b), ad1_hoeher_R = sum(b > a), p_R = fap_wilcox(b, a)) }))
st[, q_R := bh(p_R)]; M2 <- merge(st, Pp, by = "population")
print(M2[, .(population, median_ad0_R = round(median_ad0_R, 2), median_ad0 = round(median_ad0, 2), median_ad1_R = round(median_ad1_R, 2), median_ad1 = round(median_ad1, 2), p_R = signif(p_R, 3), p = signif(p, 3), q_R = signif(q_R, 3), q_bh = signif(q_bh, 3))])
cat(sprintf("same significance (q < 0.05) R vs Python: %s\n", all((M2$q_R < .05) == (M2$q_bh < .05))))
fwrite(M2, file.path(H, "AN_R05_abgleich_populationen.csv")); fwrite(M1, file.path(H, "AN_R05_abgleich_cluster.csv"))
fap_rows("clusters", nrow(E1), nrow(Py), nrow(M1)); fap_same("cluster medians Ad0", M1$median_ad0_R, M1$median_ad0_Py); fap_same("cluster medians Ad1", M1$median_ad1_R, M1$median_ad1_Py)
fap_same("cluster p", M1$p_R, M1$p_Py); fap_same("cluster q", M1$q, M1$q_bh)
# (2) uses gates read by a second program (CytoML); single events at the gate borders differ, hence wider tolerances
nP <- Py2$n[match(R2$probe, Py2$probe)]; fap_rows("samples", nrow(R2), nrow(Py2)); fap_same("cells per sample, relative", R2$n_R / nP, rep(1, length(nP)), 0.01); fap_rows("populations", nrow(st), nrow(Pp), nrow(M2))
fap_same("population medians Ad0 (percentage points)", M2$median_ad0_R, M2$median_ad0, 0.2); fap_same("population medians Ad1 (percentage points)", M2$median_ad1_R, M2$median_ad1, 0.2)
fap_same("population p", M2$p_R, M2$p, 0.02); fap_same("population q", M2$q_R, M2$q_bh, 0.02)
fap_finish()
