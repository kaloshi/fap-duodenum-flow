# NB_R01 - independent R check of NB_01 (own FCS reading, gate membership GS_01, artefacts CL_01, thresholds) and NB_02 (signature, Spigelman, key readouts).
suppressMessages({ library(flowCore); library(data.table); library(reticulate) })
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R")); H <- fap_stage("nkt_bcells"); V <- FAP_DATA
setwd(fap_stage("nkt_bcells"))
A <- fap_stage("nkt_analysis"); G <- fap_stage("nkt_gating"); np <- import("numpy")
CY <- fread(fap_ref("NKT_THRESHOLDS")); S5 <- setNames(CY$schwelle, CY$marker)
P <- fread(file.path(A, "AN_02_proben.csv"), colClasses = list(character = "spender")); GZ <- fread(file.path(G, "GS_01_zahlen.csv"))
FOX <- readLines(file.path(A, "AN_01b_foxp3_proben.txt"))
lies <- function(f) { fc <- read.FCS(f, transformation = FALSE, truncate_max_range = FALSE); x <- exprs(fc); colnames(x) <- pData(parameters(fc))$name; x }
res <- list()
for (i in seq_len(nrow(P))) {
  p <- P[i]
  g <- GZ[startsWith(gruppe, sprintf("Run %d", p$run)) & grepl(" gefärbt", gruppe) & startsWith(datei, p$well)][1]
  ms <- np$load(file.path(G, "GS_01_mitglied", paste0(gsub("(*UCP)[^\\w.-]+", "_", g$gruppe, perl = TRUE), "__", g$datei, ".npy")))
  X <- lies(list.files(file.path(V, sprintf("NK_Run_%d_entmischt", p$run), "FCS", "FINAL_K"), paste0("^", p$well, " "), full.names = TRUE))
  ca <- np$load(file.path(fap_stage("nkt_artefacts"), "CL_01_mitglied", sprintf("Run%d_%s.npy", p$run, p$well)))
  art <- rep(FALSE, nrow(X)); art[as.integer(ca[ca[, 3] == 1, 1]) + 1L] <- TRUE
  sel <- as.logical(ms) & !art; Z <- asinh(X[sel, , drop = FALSE] / 6000); ps <- function(m) Z[, m] > S5[[m]]
  lin <- Z[, "Lineage"] > 1; cd3 <- ps("CD3"); b <- lin & ps("HLA-DR") & !cd3; t <- !lin & cd3; cd4 <- t & ps("CD4") & !ps("CD8a")
  r <- data.table(probe = p$probe, n_gate = nrow(Z), n_lin_neg = sum(!lin), n_b = sum(b), n_T = sum(t), cx = NA_real_, cxpd = NA_real_)
  if (!(p$probe %in% FOX) && sum(cd4) >= 20) { r$cx <- 100 * sum(cd4 & ps("CXCR5")) / sum(cd4); r$cxpd <- 100 * sum(cd4 & ps("CXCR5") & ps("PD-1")) / sum(cd4) }
  res[[i]] <- r
}
R <- rbindlist(res); Py <- fread(file.path(H, "NB_01_je_probe.csv"))
M <- merge(R, Py, by = "probe")
cat(sprintf("NB_01: samples %d; n_gate equal %d, Lin− equal %d, B equal %d, T equal %d; CXCR5 max |Δ| %.1e, CXCR5+PD-1+ max |Δ| %.1e\n", nrow(M),
            sum(M$n_gate == M$n_gate_ohne_art), sum(M$n_lin_neg.x == M$n_lin_neg.y), sum(M$n_b == M$n_b_aehnlich), sum(M$n_T.x == M$n_T.y),
            max(abs(M$cx - M$cxcr5_pct_cd4), na.rm = TRUE), max(abs(M$cxpd - M$cxcr5_pd1_pct_cd4), na.rm = TRUE)))
stopifnot(all(M$n_b == M$n_b_aehnlich), all(M$n_lin_neg.x == M$n_lin_neg.y), all(M$n_gate == M$n_gate_ohne_art))

# NB_02, independent
R[, L3 := n_lin_neg + n_b]; R[, bpct := 100 * n_b / L3]
S14 <- fread(file.path(A, "AN_14_abundanz_je_probe.csv")); P05 <- fread(file.path(A, "AN_05_populationen_je_probe.csv")); I24 <- fread(file.path(A, "AN_24_je_probe.csv"))
I11 <- fread(file.path(A, "AN_11_ilc_je_probe.csv"))[fassung == "FINAL_K"]; setnames(I11, setdiff(names(I11), "probe"), paste0("i11_", setdiff(names(I11), "probe")))
D <- Reduce(function(x, y) merge(x, y, by = "probe"), list(R, P[, .(probe, spender, ad)], S14, P05[, .(probe, n_N, T_CD4, T_CD8_TRM_CD69_CD103, N_CD69_CD103)], I24[, .(probe, n_ie, ie_pct_T, ie_pct_trm)], I11))
D <- D[!(fap_pad(spender) %in% fap_excluded_donors())]
D[, tpct := 100 * n_T / n_lin_neg]; D[, gewebe := fifelse(ad == "Ad0", "normal", "Adenom")]
SIG <- list("naive CD4 % T" = D[["CD4 CD45RA+RO-"]] / D$tpct * 100, "naive CD8 % T" = D[["CD8 CD45RA+RO-"]] / D$tpct * 100, "Treg % T" = D$Treg / D$tpct * 100,
            "CD4 % T" = D$T_CD4, "CXCR5+ % CD4" = D$cx, "CXCR5+PD-1+ % CD4" = D$cxpd, "CD8 TRM % T" = D$T_CD8_TRM_CD69_CD103, "IE-TRM % T" = D$ie_pct_T)
F1 <- rbindlist(lapply(c("alle", "normal", "Adenom"), function(gw) { m <- if (gw == "alle") rep(TRUE, nrow(D)) else D$gewebe == gw
  x <- rbindlist(lapply(names(SIG), function(s) { ok <- m & !is.na(SIG[[s]]); ct <- suppressWarnings(cor.test(D$bpct[ok], SIG[[s]][ok], method = "spearman", exact = FALSE))
    data.table(gewebe = gw, signatur = s, n = sum(ok), rho = unname(ct$estimate), p = ct$p.value) })); x[, q := p.adjust(p, "BH")]; x }))
P1 <- fread(file.path(H, "NB_02_F1_signatur.csv")); m1 <- merge(F1, P1, by = c("gewebe", "signatur"))
cat(sprintf("F1: %d rows; max |Δρ| %.1e, |Δp| %.1e, |Δq| %.1e\n", nrow(m1), max(abs(m1$rho.x - m1$rho.y)), max(abs(m1$p.x - m1$p.y)), max(abs(m1$q.x - m1$q.y))))

KP <- fread(file.path(fap_stage("nkt_spigelman"), "SP_01_klinik_je_spender.csv"), colClasses = list(character = "spender"))
D0 <- copy(D); D0[, spender := formatC(as.integer(spender), width = 4, flag = "0")]; fol <- D0$bpct >= 5
EP <- list(c("IE-TRM % T", "bisher", "ie_pct_T"), c("IE-TRM % TRM", "bisher", "ie_pct_trm"), c("CD8 TRM % T", "bisher", "T_CD8_TRM_CD69_CD103"),
           c("CD3− CD69+CD103+ % CD3−", "bisher", "N_CD69_CD103"), c("ILC gesamt % Lin−", "bisher", "i11_ILC gesamt"), c("ILC NKp44− CRTH2− % Lin−", "bisher", "i11_ILC NKp44− CRTH2− (ILC1/ILC3 NKp44−)"),
           c("Anteil NKp44− an ILC", "bisher", "i11_Anteil NKp44− CRTH2− an ILC"))
W <- list()
wert <- function(e) {
  if (e[2] == "bisher") return(D0[[e[3]]])
  switch(e[1], "T gesamt % L3" = 100 * D0$n_T / D0$L3, "CD8 TRM % L3" = D0$T_CD8_TRM_CD69_CD103 / 100 * D0$n_T / D0$L3, "IE-TRM % L3" = 100 * D0$n_ie / D0$L3,
         "CD3− CD69+CD103+ % L3" = D0$N_CD69_CD103 / 100 * D0$n_N / D0$L3, "ILC gesamt % L3" = D0[["i11_ILC gesamt"]] / 100 * D0$n_lin_neg / D0$L3,
         "ILC3 NKp44+ % L3" = D0[["i11_ILC3 NKp44+"]] / 100 * D0$n_lin_neg / D0$L3, "ILC NKp44− % L3" = D0[["i11_ILC NKp44− CRTH2− (ILC1/ILC3 NKp44−)"]] / 100 * D0$n_lin_neg / D0$L3)
}
EP <- c(EP, lapply(c("T gesamt % L3", "CD8 TRM % L3", "IE-TRM % L3", "CD3− CD69+CD103+ % L3", "ILC gesamt % L3", "ILC3 NKp44+ % L3", "ILC NKp44− % L3"), function(x) c(x, "L3", "")))
for (e in EP) for (var in c("alle", "ohne Follikel-Verdacht")) {
  v <- wert(e); if (var != "alle") v[fol] <- NA
  d <- data.table(sp = D0$spender, g = D0$gewebe, v = v)
  for (gw in c("normal", "Adenom", "Δ Adenom − normal")) {
    s <- if (gw == "Δ Adenom − normal") { w <- merge(d[g == "Adenom", .(sp, a = v)], d[g == "normal", .(sp, n = v)], by = "sp"); w[!is.na(a) & !is.na(n), .(sp, v = a - n)] } else d[g == gw & !is.na(v), .(sp, v)]
    s <- merge(s, KP, by.x = "sp", by.y = "spender")
    for (par in c("P1_summe", "P5_anzahl_polypen")) { ok <- !is.na(s[[par]]); if (sum(ok) < 10) next
      ct <- suppressWarnings(cor.test(s[[par]][ok], s$v[ok], method = "spearman", exact = FALSE))
      W[[length(W) + 1]] <- data.table(endpunkt = e[1], nenner = e[2], variante = var, gewebe = gw, parameter = par, n = sum(ok), rho = unname(ct$estimate), p = ct$p.value) }
  }
}
W <- rbindlist(W); Pn <- fread(file.path(H, "NB_02_neubewertung_lang.csv")); m2 <- merge(W, Pn, by = c("endpunkt", "nenner", "variante", "gewebe", "parameter"), all = TRUE)
cat(sprintf("re-evaluation: R %d, Python %d, shared %d; n equal %d; max |Δρ| %.1e, |Δp| %.1e\n", nrow(W), nrow(Pn), sum(!is.na(m2$rho.x) & !is.na(m2$rho.y)),
            sum(m2$n.x == m2$n.y, na.rm = TRUE), max(abs(m2$rho.x - m2$rho.y)), max(abs(m2$p.x - m2$p.y))))
fwrite(W, "NB_R01_neubewertung_R.csv"); stopifnot(nrow(W) == nrow(Pn), !anyNA(m2$rho.x), !anyNA(m2$rho.y), max(abs(m2$p.x - m2$p.y)) < 1e-9, max(abs(m1$p.x - m1$p.y)) < 1e-9)
cat("CHECK PASSED\n")
