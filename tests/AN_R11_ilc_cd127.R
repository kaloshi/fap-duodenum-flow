# AN_R11 - independent check (R) of AN_11: own CytoML gate (GS_R01), same rules (thresholds from unstained samples per sample/version), paired Wilcoxon and BH per version
suppressMessages({ library(flowCore); library(data.table); library(reticulate) })
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R")); H <- fap_stage("nkt_analysis"); V <- FAP_DATA; np <- import("numpy")
setwd(fap_stage("nkt_analysis"))
CY <- fread(fap_ref("NKT_THRESHOLDS")); S5 <- setNames(CY$schwelle, CY$marker)
P <- fread(file.path(H, "AN_02_proben.csv")); PA <- fread(file.path(H, "AN_04_paare.csv")); FAS <- c("FINAL_K", "V7_187_DT3", "G2P2_187_DT"); UM <- c("CD127", "CD94", "CD4", "CRTH2", "NKp44", "CD3")
lies <- function(f) exprs(read.FCS(f, transformation = FALSE, truncate_max_range = FALSE)); erg <- list()
for (i in seq_len(nrow(P))) {
  p <- P[i]; gi <- as.integer(readLines(file.path(fap_stage("nkt_gating"), "GS_R01_mitglied", sprintf("Run%d_%s.txt", p$run, p$well)))) + 1L
  ca <- np$load(file.path(fap_stage("nkt_artefacts"), "CL_01_mitglied", sprintf("Run%d_%s.npy", p$run, p$well))); E <- file.path(V, sprintf("NK_Run_%d_entmischt", p$run))
  for (fa in FAS) {
    X <- lies(list.files(file.path(E, "FCS", fa), paste0("^", p$well, " "), full.names = TRUE)); art <- rep(FALSE, nrow(X)); art[as.integer(ca[ca[, 3] == 1, 1]) + 1L] <- TRUE
    X <- X[(seq_len(nrow(X)) %in% gi) & !art, , drop = FALSE]; U <- lies(list.files(file.path(E, "FCS_ungefaerbt_B", fa), paste0("^F", substr(p$well, 2, 3), " "), full.names = TRUE))
    fq <- quantile(X[, "FSC-A"], c(.025, .975), type = 7); sq <- quantile(X[, "SSC-A"], c(.025, .975), type = 7)
    U <- U[U[, "FSC-A"] >= fq[1] & U[, "FSC-A"] <= fq[2] & U[, "SSC-A"] >= sq[1] & U[, "SSC-A"] <= sq[2], , drop = FALSE]
    a <- function(M, m) asinh(M[, m] / 6000); t <- setNames(sapply(UM, function(m) unname(quantile(a(U, m), .995, type = 7))), UM); ps <- function(m) a(X, m) > t[[m]]
    # strictly CD3-
    lin <- a(X, "Lineage") <= 1; ilc <- lin & !ps("CD3") & ps("CD127") & !ps("CD94") & !ps("CD4"); n <- sum(lin)
    erg[[length(erg) + 1]] <- data.table(probe = p$probe, fassung = fa, `ILC gesamt` = 100 * sum(ilc) / n, `ILC2 (CRTH2+)` = 100 * sum(ilc & ps("CRTH2")) / n,
      `ILC3 NKp44+` = 100 * sum(ilc & !ps("CRTH2") & ps("NKp44")) / n, `ILC NKp44− CRTH2− (ILC1/ILC3 NKp44−)` = 100 * sum(ilc & !ps("CRTH2") & !ps("NKp44")) / n,
      `Anteil NKp44− CRTH2− an ILC` = if (sum(ilc) >= 20) 100 * sum(ilc & !ps("CRTH2") & !ps("NKp44")) / sum(ilc) else NA_real_)
  }
}
R <- rbindlist(erg); Py <- fread(file.path(H, "AN_11_ilc_ad0_ad1.csv")); gr <- unique(Py$groesse)
st <- rbindlist(lapply(FAS, function(fa) rbindlist(lapply(gr, function(g) { Rf <- R[fassung == fa]; v <- setNames(Rf[[g]], Rf$probe); a <- v[PA$ad0]; b <- v[PA$ad1]; ok <- is.finite(a) & is.finite(b)
  data.table(fassung = fa, groesse = g, med_ad0_R = median(a[ok]), med_ad1_R = median(b[ok]), p_R = fap_wilcox(b[ok], a[ok])) }))))
st[, q_R := p.adjust(p_R, "BH"), by = fassung]; M <- merge(st, Py, by = c("fassung", "groesse"))
print(M[, .(fassung, groesse, med_ad0_R = round(med_ad0_R, 3), median_ad0 = round(median_ad0, 3), med_ad1_R = round(med_ad1_R, 3), median_ad1 = round(median_ad1, 3), q_R = signif(q_R, 2), q_bh = signif(q_bh, 2))])
cat("same significance (q < 0.05):", all((M$q_R < .05) == (M$q_bh < .05)), "\n"); fwrite(M, file.path(H, "AN_R11_abgleich.csv"))
# gates read by a second program (CytoML); single events at the gate borders differ, hence the tolerances
fap_rows("tests", nrow(st), nrow(Py), nrow(M)); fap_same("medians Ad0 (percentage points)", M$med_ad0_R, M$median_ad0, 0.05); fap_same("medians Ad1 (percentage points)", M$med_ad1_R, M$median_ad1, 0.05)
fap_same("p", M$p_R, M$p, 0.03); fap_same("q", M$q_R, M$q_bh, 0.03)
fap_finish()
