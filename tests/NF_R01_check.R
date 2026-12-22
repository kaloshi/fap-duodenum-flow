# NF_R01 - independent R check of NF_01 (readouts from counts, paired tests with explicit `exact`, r_rb, bootstrap interval, BH), NF_02 (Spigelman, % L3), NF_02b (NK markers, % L3),
# NF_05 (AR/ER from FCS, flowCore) and the numbers shown in titles of NF_03. Usage: Rscript NF_R01_check.R
suppressMessages({ library(data.table); library(flowCore); library(reticulate) })
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R")); H <- fap_stage("nkt_final"); V <- FAP_DATA
setwd(fap_stage("nkt_final"))
A <- fap_stage("nkt_analysis"); SPH <- fap_stage("nkt_spigelman")
md <- function(a, b) if (any(is.na(a) != is.na(b))) Inf else max(0, abs(a - b), na.rm = TRUE)   # max. deviation; missing values must agree
ok_all <- TRUE; chk <- function(name, cond) { cat(sprintf("%-60s %s\n", name, if (isTRUE(cond)) "OK" else "ERROR")); if (!isTRUE(cond)) ok_all <<- FALSE }
P <- fread(file.path(A, "AN_02_proben.csv"), colClasses = list(character = "spender")); P[, spender := fap_pad(spender)]; EXCL <- fap_excluded_samples(P$probe, P$spender); P <- P[!(probe %in% EXCL)]
NB <- fread(file.path(fap_stage("nkt_bcells"), "NB_01_je_probe.csv"))
F5 <- fread(file.path(A, "AN_05_populationen_je_probe.csv")); S14 <- fread(file.path(A, "AN_14_abundanz_je_probe.csv"))
I11 <- fread(file.path(A, "AN_11_ilc_je_probe.csv"))[fassung == "FINAL_K"]; setnames(I11, setdiff(names(I11), c("probe", "fassung")), paste0("i11_", setdiff(names(I11), c("probe", "fassung")))); I24 <- fread(file.path(A, "AN_24_je_probe.csv"))
PA <- fread(file.path(A, "AN_04_paare.csv"))[!(ad0 %in% EXCL) & !(ad1 %in% EXCL)]
D <- merge(P[, .(probe, spender, ad, n_analyse)], NB[, .(probe, n_b = n_b_aehnlich)], by = "probe")
D[, L3 := n_analyse + n_b]; D[, fol := 100 * n_b / L3 >= 5]
D <- merge(merge(merge(merge(D, F5, by = "probe"), S14, by = "probe"), I11[, !"fassung"], by = "probe"), I24[, .(probe, n_trm, n_ie, ie_pct_trm, ie_pct_T, trm_pct_T, sex)], by = "probe")
f <- D$n_analyse / D$L3
K <- list()
for (x in list(c("T_CD4", "CD4 (% T)"), c("T_CD8", "CD8 (% T)"), c("T_gd", "γδ T (% T)"), c("T_CD8_TRM_CD69_CD103", "CD8 TRM CD69+CD103+ (% T)"), c("T_CD4_TRM_CD69_CD103", "CD4 TRM CD69+CD103+ (% T)"),
               c("T_CD8_CD94", "CD8 CD94+ (% T)"), c("T_CD56", "T CD56+ (% T)"), c("N_CD69_CD103", "CD3− CD69+CD103+ (% CD3−)"), c("N_NK_CD56_oder_CD94", "CD3− CD56+ oder CD94+ (% CD3−)"),
               c("N_ILC3_ckit_NKp44", "CD3− c-kit+ NKp44+ (% CD3−)"), c("N_ILC2_CRTH2", "CD3− CRTH2+ (% CD3−)"))) K[[x[2]]] <- list("F1 Gating-Populationen", D[[x[1]]])
K[["T gesamt (% L3)"]] <- list("F2 Linien % L3", 100 * D$n_T / D$L3); K[["CD3− gesamt (% L3)"]] <- list("F2 Linien % L3", 100 * D$n_N / D$L3); K[["B-ähnlich (% L3)"]] <- list("F2 Linien % L3", 100 * D$n_b / D$L3)
LIN <- list("γδ T" = "gd T", "CD4" = c("CD4 CD45RA+RO-", "CD4 Gedaechtnis", "CD4 Trm CD103+", "Treg"), "CD8" = c("CD8 CD45RA+RO-", "CD8 CD69-", "CD8 CD69+ CD103-", "CD8 Trm"),
            "IEL-artige T (CD8dim/CD8−)" = "IEL-artige T (CD8dim/CD8-)", "DP T" = "DP T", "NK" = "NK", "ILC" = c("ILC2 (CRTH2+)", "ILC3 NKp44+", "ILC NKp44- (ILC1/ILC3 NKp44-)"))
for (l in names(LIN)) K[[paste0("Linie: ", l, " (% L3)")]] <- list("F2 Linien % L3", rowSums(D[, LIN[[l]], with = FALSE]) * f)
for (s in setdiff(names(S14), c("probe", "nicht zuordenbar"))) K[[paste0(s, " (% L3)")]] <- list("F3 Sublinien % L3", D[[s]] * f)
K[["IE-TRM (% CD8 TRM)"]] <- list("F4 IE-TRM", D$ie_pct_trm); K[["IE-TRM (% T)"]] <- list("F4 IE-TRM", D$ie_pct_T); K[["IE-TRM (% L3)"]] <- list("F4 IE-TRM", 100 * D$n_ie / D$L3)
K[["CD8 TRM (% T)"]] <- list("F4 IE-TRM", D$trm_pct_T)  # CD8 Trm (% L3) is listed in F3 only
for (s in c("ILC gesamt", "ILC2 (CRTH2+)", "ILC3 NKp44+", "ILC NKp44− CRTH2− (ILC1/ILC3 NKp44−)")) K[[paste0("ILC streng CD3−: ", s, " (% L3)")]] <- list("F5 ILC", D[[paste0("i11_", s)]] * f)
K[["ILC streng CD3−: Anteil NKp44− CRTH2− an ILC (%)"]] <- list("F5 ILC", D[["i11_Anteil NKp44− CRTH2− an ILC"]])
# comparison of readouts per sample
PyW <- fread(file.path(H, "NF_01_je_probe.csv")); setkey(PyW, probe); setkey(D, probe)
mx <- max(sapply(names(K), function(k) max(abs(K[[k]][[2]] - PyW[D$probe][[k]]), na.rm = TRUE)))
chk(sprintf("NF_01 readouts per sample (%d readouts, max |Δ| %.1e)", length(K), mx), mx < 1e-9)
chk("follicle-suspect flag identical", all(D$fol == PyW[D$probe]$follikel_verdacht))
# Tests
U <- as.matrix(fread(file.path(H, "NF_bootstrap_U.csv")))
rrb <- function(d) { d <- d[d != 0]; if (!length(d)) return(NA_real_); r <- rank(abs(d)); (sum(r[d > 0]) - sum(r[d < 0])) / sum(r) }
FOL <- D[fol == TRUE, probe]
VAR <- list(PA, PA[!(ad0 %in% FOL) & !(ad1 %in% FOL)])
names(VAR) <- c(sprintf("Hauptanalyse (%d Paare)", nrow(PA)), "Sensitivität: ohne Follikel-Verdacht")
DD <- copy(D); setkey(DD, probe); RR <- list()
for (v in names(VAR)) { pa <- VAR[[v]]
  for (k in names(K)) { x <- setNames(K[[k]][[2]], D$probe); a <- x[pa$ad0]; b <- x[pa$ad1]; ok <- is.finite(a) & is.finite(b); a <- a[ok]; b <- b[ok]; n <- length(a); d <- b - a
    bt <- sapply(1:nrow(U), function(i) rrb(d[floor(U[i, 1:n] * n) + 1]))
    dz <- d[d != 0]; ex <- length(dz) < 50 && !any(duplicated(rank(abs(dz)))) && length(dz) == n  # exact only without ties and zeros (default of R < 4.6)
    p <- if (n < 5) NA_real_ else if (!length(dz)) 1 else suppressWarnings(wilcox.test(b, a, paired = TRUE, exact = ex, correct = TRUE)$p.value)   # no difference in any pair: p = 1
    RR[[length(RR) + 1]] <- data.table(variante = v, familie = K[[k]][[1]], kennwert = k, n_paare = n, r_rb = rrb(d), ki_unten = unname(quantile(bt, .025, na.rm = TRUE)),
                                       ki_oben = unname(quantile(bt, .975, na.rm = TRUE)), p = p) } }
RR <- rbindlist(RR); RR[, q_bh := p.adjust(p, "BH"), by = .(variante, familie)]
Py <- fread(file.path(H, "NF_01_ad0_ad1.csv")); m <- merge(RR, Py, by = c("variante", "kennwert"))
chk(sprintf("NF_01 tests: %d/%d rows; max |Δp| %.1e, |Δq| %.1e", nrow(m), nrow(Py), md(m$p.x, m$p.y), md(m$q_bh.x, m$q_bh.y)),
    nrow(m) == nrow(Py) && md(m$p.x, m$p.y) < 1e-9 && md(m$q_bh.x, m$q_bh.y) < 1e-9 && all(m$n_paare.x == m$n_paare.y))
chk(sprintf("NF_01 r_rb and bootstrap CI: max |Δ| %.1e / %.1e", md(m$r_rb.x, m$r_rb.y), max(md(m$ki_unten.x, m$ki_unten.y), md(m$ki_oben.x, m$ki_oben.y))),
    md(m$r_rb.x, m$r_rb.y) < 1e-12 && max(md(m$ki_unten.x, m$ki_unten.y), md(m$ki_oben.x, m$ki_oben.y)) < 1e-12)
# NF_02 Spigelman % L3
KP <- fread(file.path(SPH, "SP_01_klinik_je_spender.csv"), colClasses = list(character = "spender"))
PAR <- c(P1_summe = "spearman", P2_stadium_III_IV = "mw", P3_summe_papille = "spearman", P4_max_score = "spearman", P5_anzahl_polypen = "spearman", P6_groesse_mm = "spearman", P7_papillenadenom = "mw")
tst <- function(y, x, art) { ok <- is.finite(y) & is.finite(x); y <- y[ok]; x <- x[ok]
  if (art == "spearman") { if (length(y) < 10 || diff(range(y)) == 0) return(NULL); ct <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE)); return(list(n = length(y), e = unname(ct$estimate), p = ct$p.value)) }
  a <- y[x == 0]; b <- y[x == 1]; if (length(a) < 5 || length(b) < 5) return(NULL)
  list(n = length(y), e = median(b) - median(a), p = suppressWarnings(wilcox.test(b, a, exact = FALSE, correct = TRUE)$p.value)) }
spig <- function(werte, sp, ad, folv, var) { # values per sample -> series normal/adenoma/difference
  d <- data.table(sp = sp, ad = ad, v = werte, fol = folv); if (var != "Hauptanalyse") { folsp <- unique(d[fol == TRUE, sp]); d <- d[fol == FALSE] } else folsp <- character(0)
  d <- d[is.finite(v)]; w <- dcast(d, sp ~ ad, value.var = "v", fun.aggregate = mean)
  out <- list(normal = w[!is.na(Ad0), .(sp, v = Ad0)], Adenom = w[!is.na(Ad1), .(sp, v = Ad1)])
  if (all(c("Ad0", "Ad1") %in% names(w))) out[["Δ Adenom − normal"]] <- w[!is.na(Ad0) & !is.na(Ad1) & !(sp %in% folsp), .(sp, v = round(Ad1 - Ad0, 9))]
  out }
D0 <- copy(D); f0 <- D0$n_analyse / D0$L3; RS <- list()
L3K <- names(K)[grepl("% L3", names(K))]
for (var in c("Hauptanalyse", "ohne Follikel-Verdacht")) for (k in L3K) {
  x <- setNames(K[[k]][[2]], D$probe)[D0$probe]
  for (gw in names(rr <- spig(x, D0$spender, D0$ad, D0$fol, var))) { s <- merge(rr[[gw]], KP, by.x = "sp", by.y = "spender")
    for (pp in names(PAR)) { r <- tst(s$v, as.numeric(s[[pp]]), PAR[[pp]]); if (!is.null(r)) RS[[length(RS) + 1]] <- data.table(variante = var, gewebe = gw, familie = K[[k]][[1]], kennwert = k, parameter = pp, n = r$n, effekt = r$e, p = r$p) } } }
RS <- rbindlist(RS); RS[, q_bh := p.adjust(p, "BH"), by = .(variante, gewebe, familie, parameter)]
P2 <- fread(file.path(H, "NF_02_spigelman_L3.csv")); m2 <- merge(RS, P2, by = c("variante", "gewebe", "kennwert", "parameter"))
chk(sprintf("NF_02 Spigelman %% L3: %d/%d tests; max |Δp| %.1e, |Δq| %.1e", nrow(m2), nrow(P2), md(m2$p.x, m2$p.y), md(m2$q_bh.x, m2$q_bh.y)),
    nrow(m2) == nrow(P2) && nrow(RS) == nrow(P2) && md(m2$p.x, m2$p.y) < 1e-9 && md(m2$q_bh.x, m2$q_bh.y) < 1e-9)
# NF_02b NK-Marker
S9 <- fread(file.path(SPH, "SP_09_je_probe.csv")); S9 <- merge(S9, D[, .(probe, L3, fol, sp2 = spender, ad2 = ad)], by = "probe"); RC <- list()
for (var in c("Hauptanalyse", "ohne Follikel-Verdacht")) for (pop in c("IE-TRM", "Nicht-IE CD8 TRM", "CD8 Trm gesamt")) for (mk in c("CD56", "CD94", "NKp44", "GranzymeB", "CD49a", "NK3_ge1")) {
  g <- S9[population == pop]; bez <- list("% der Population" = g[[paste0("pct_", mk)]])
  if (mk != "NK3_ge1") bez[["% aller Lymphozyten (L3)"]] <- 100 * g[[paste0("npos_", mk)]] / g$L3
  for (bz in names(bez)) { rr <- spig(round(bez[[bz]], 9), g$sp2, g$ad2, g$fol, var)
    for (gw in names(rr)) { s <- merge(rr[[gw]], KP, by.x = "sp", by.y = "spender")
      for (pp in names(PAR)) { r <- tst(s$v, as.numeric(s[[pp]]), PAR[[pp]]); if (!is.null(r)) RC[[length(RC) + 1]] <- data.table(variante = var, gewebe = gw, population = pop, marker = mk, bezug = bz, parameter = pp, p = r$p) } } } }
RC <- rbindlist(RC); RC[, q_bh := p.adjust(p, "BH"), by = .(variante, gewebe, parameter, bezug)]
P2b <- fread(file.path(H, "NF_02b_C_spigelman.csv")); m3 <- merge(RC, P2b, by = c("variante", "gewebe", "population", "marker", "bezug", "parameter"))
chk(sprintf("NF_02b NK markers: %d/%d tests; max |Δp| %.1e, |Δq| %.1e", nrow(m3), nrow(P2b), md(m3$p.x, m3$p.y), md(m3$q_bh.x, m3$q_bh.y)),
    nrow(m3) == nrow(P2b) && md(m3$p.x, m3$p.y) < 1e-9 && md(m3$q_bh.x, m3$q_bh.y) < 1e-9)
# NF_03 title values: figure 1C (from NF_01) and figure 3D without follicle-suspect samples
TW <- fread(file.path(H, "Abbildungen", "NF_03_titelwerte.csv"))
f1 <- TW[abbildung == "Figure1C"]; h <- RR[startsWith(variante, "Hauptanalyse")]
want <- h[match(vapply(fap_decision("figure_panels.yml")$nf03_figure1c, function(d) d$readout, ""), fap_rename_keys(kennwert))]
chk("Fig. 1C P/q = main analysis (all pairs)", md(f1$p, want$p) < 1e-9 && md(f1$q, want$q_bh) < 1e-9 && all(f1$n == nrow(PA)))
F3 <- fread(file.path(H, "Abbildungen", "Fig3D_sensitivitaet.csv"))[variante == "ohne Follikel"]
for (gw in c("normal", "Adenom")) { x <- setNames(D0$ie_pct_trm, D0$probe); d <- data.table(sp = D0$spender, ad = D0$ad, v = x, fol = D0$fol)[ad == (if (gw == "normal") "Ad0" else "Ad1") & fol == FALSE]
  s <- merge(d, KP, by.x = "sp", by.y = "spender"); ct <- suppressWarnings(cor.test(s$P1_summe, s$v, method = "spearman", exact = FALSE))
  chk(sprintf("Fig. 3D without follicle-suspect, %s (ρ %.3f, n %d)", gw, ct$estimate, nrow(s)), abs(ct$p.value - F3[gewebe == gw]$p) < 1e-9 && nrow(s) == F3[gewebe == gw]$n) }
# NF_05 AR/ER recalculated from FCS
np <- import("numpy"); G <- fap_stage("nkt_gating"); GZ <- fread(file.path(G, "GS_01_zahlen.csv"))
CY <- fread(fap_ref("NKT_THRESHOLDS")); cd3t <- CY[marker == "CD3", schwelle]
lies <- function(f) { fc <- read.FCS(f, transformation = FALSE, truncate_max_range = FALSE); x <- exprs(fc); colnames(x) <- pData(parameters(fc))$name; x }
R5 <- list()
for (i in seq_len(nrow(P))) { p <- P[i]; E <- file.path(V, sprintf("NK_Run_%d_entmischt", p$run))
  g <- GZ[startsWith(gruppe, sprintf("Run %d", p$run)) & grepl(" gefärbt", gruppe) & startsWith(datei, p$well)][1]
  ms <- np$load(file.path(G, "GS_01_mitglied", paste0(gsub("(*UCP)[^\\w.-]+", "_", g$gruppe, perl = TRUE), "__", g$datei, ".npy")))
  ca <- np$load(file.path(fap_stage("nkt_artefacts"), "CL_01_mitglied", sprintf("Run%d_%s.npy", p$run, p$well))); art <- rep(FALSE, length(ms)); art[as.integer(ca[ca[, 3] == 1, 1]) + 1L] <- TRUE
  FK <- lies(list.files(file.path(E, "FCS", "FINAL_K"), paste0("^", p$well, " "), full.names = TRUE)); sel <- as.logical(ms) & !art & asinh(FK[, "Lineage"] / 6000) <= 1
  t <- asinh(FK[sel, "CD3"] / 6000) > cd3t; fq <- quantile(FK[, "FSC-A"], c(.025, .975), type = 7); sq <- quantile(FK[, "SSC-A"], c(.025, .975), type = 7)
  for (fs in c("FINAL", "FINAL_K")) { X <- if (fs == "FINAL_K") FK else lies(list.files(file.path(E, "FCS", fs), paste0("^", p$well, " "), full.names = TRUE))
    Uu <- lies(list.files(file.path(E, "FCS_ungefaerbt_B", fs), paste0("^F", substr(p$well, 2, 3), " "), full.names = TRUE)); Uu <- Uu[Uu[, "FSC-A"] >= fq[1] & Uu[, "FSC-A"] <= fq[2] & Uu[, "SSC-A"] >= sq[1] & Uu[, "SSC-A"] <= sq[2], , drop = FALSE]
    r <- data.table(probe = p$probe, fassung = fs)
    for (mk in c("AndrogenR", "EstrogenR")) { z <- asinh(X[sel, mk] / 6000); thr <- unname(quantile(asinh(Uu[, mk] / 6000), .995, type = 7))
      r[[paste0(mk, "_median_T")]] <- median(z[t]); r[[paste0(mk, "_pos_T")]] <- 100 * mean(z[t] > thr); r[[paste0(mk, "_pos_CD3neg")]] <- 100 * mean(z[!t] > thr) }
    r$rho_AR_ER_T <- cor(asinh(X[sel, "AndrogenR"] / 6000)[t], asinh(X[sel, "EstrogenR"] / 6000)[t], method = "spearman"); R5[[length(R5) + 1]] <- r } }
R5 <- rbindlist(R5); P5 <- fread(file.path(H, "NF_05_je_probe.csv")); m5 <- merge(R5, P5, by = c("probe", "fassung"))
cols <- c("AndrogenR_median_T", "AndrogenR_pos_T", "AndrogenR_pos_CD3neg", "EstrogenR_median_T", "EstrogenR_pos_T", "EstrogenR_pos_CD3neg", "rho_AR_ER_T")
mx5 <- max(sapply(cols, function(cc) max(abs(m5[[paste0(cc, ".x")]] - m5[[paste0(cc, ".y")]]))))
chk(sprintf("NF_05 AR/ER per sample from FCS (%d rows, max |Δ| %.1e)", nrow(m5), mx5), nrow(m5) == nrow(P5) && mx5 < 1e-6)
G5 <- fread(file.path(H, "NF_05_geschlecht.csv")); P5 <- merge(P5, P[, .(probe, ad)], by = "probe", suffixes = c("", ".p"))
pg <- sapply(seq_len(nrow(G5)), function(i) { d <- P5[fassung == G5$fassung[i] & ad == "Ad0"]; suppressWarnings(wilcox.test(d[sex == "w"][[G5$kennwert[i]]], d[sex == "m"][[G5$kennwert[i]]], exact = FALSE, correct = TRUE)$p.value) })
chk(sprintf("NF_05 comparison by sex (%d tests, max |Δp| %.1e)", nrow(G5), md(pg, G5$p_mw)), md(pg, G5$p_mw) < 1e-9)
cat(if (ok_all) "CHECK PASSED\n" else "CHECK FAILED\n"); if (!ok_all) quit(status = 1)
