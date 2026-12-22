# SG_R01 - independent R check of SG_01 (K1-K4, interaction, effect sizes, BH) for both panels.
suppressMessages(library(data.table))
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R")); H <- fap_stage("spigelman_groups"); V <- FAP_DATA
setwd(fap_stage("spigelman_groups"))
NKF <- fap_stage("nkt_final"); MAN <- fap_stage("mac_adenoma")
rrb <- function(d) { d <- d[d != 0]; if (!length(d)) return(NA_real_); r <- rank(abs(d)); (sum(r[d > 0]) - sum(r[d < 0])) / sum(r) }
wx <- function(b, a) { d <- b - a; dz <- d[d != 0]; if (!length(dz)) return(1); ex <- length(dz) < 50 && !any(duplicated(rank(abs(dz)))) && length(dz) == length(d)
  suppressWarnings(wilcox.test(b, a, paired = TRUE, exact = ex, correct = TRUE)$p.value) }
mw <- function(h, l) suppressWarnings(wilcox.test(h, l, exact = FALSE, correct = TRUE)$p.value)
cl <- function(h, l) mean(sign(outer(h, l, "-")))
kontr <- function(panel, var, W, PA, FAM, grp) {
  out <- list(); PA <- PA[spender %in% names(grp)[!is.na(grp)]]; PA[, g := grp[spender]]; W[, g := grp[spender]]
  for (i in seq_len(nrow(FAM))) { k <- FAM$kennwert[i]; x <- setNames(W[[k]], W$probe)
    for (gg in 0:1) { p_ <- PA[g == gg]; a <- x[p_$ad0]; b <- x[p_$ad1]; m <- is.finite(a) & is.finite(b); a <- a[m]; b <- b[m]
      out[[length(out) + 1]] <- data.table(panel = panel, variante = var, familie = FAM$familie[i], metrik = FAM$metrik[i], kennwert = k, kontrast = c("K1", "K2")[gg + 1], n1 = length(a),
                                           effekt = rrb(b - a), p = if (length(a) >= 5) wx(b, a) else NA_real_) }
    for (adx in c("Ad0", "Ad1")) { lo <- W[ad == adx & g == 0 & is.finite(get(k))][[k]]; hi <- W[ad == adx & g == 1 & is.finite(get(k))][[k]]; ok <- length(lo) >= 5 && length(hi) >= 5
      out[[length(out) + 1]] <- data.table(panel = panel, variante = var, familie = FAM$familie[i], metrik = FAM$metrik[i], kennwert = k, kontrast = if (adx == "Ad0") "K3" else "K4", n1 = length(lo),
                                           effekt = if (ok) cl(hi, lo) else NA_real_, p = if (ok) mw(hi, lo) else NA_real_) }
    dl <- lapply(0:1, function(gg) { p_ <- PA[g == gg]; v <- x[p_$ad1] - x[p_$ad0]; round(v[is.finite(v)], 9) }); ok <- all(lengths(dl) >= 5)
    out[[length(out) + 1]] <- data.table(panel = panel, variante = var, familie = FAM$familie[i], metrik = FAM$metrik[i], kennwert = k, kontrast = "I", n1 = length(dl[[1]]),
                                         effekt = if (ok) cl(dl[[2]], dl[[1]]) else NA_real_, p = if (ok) mw(dl[[2]], dl[[1]]) else NA_real_) }
  rbindlist(out) }
KPN <- fread(file.path(fap_stage("nkt_spigelman"), "SP_01_klinik_je_spender.csv"), colClasses = list(character = "spender")); gN <- setNames(KPN$P2_stadium_III_IV, KPN$spender)
WN <- fread(file.path(NKF, "NF_01_je_probe.csv"), colClasses = list(character = "spender"))
FN <- fread(file.path(NKF, "NF_01_kennwerte_familien.csv")); FN[, metrik := ""]
PN <- fread(file.path(fap_stage("nkt_spigelman_input"), "AN_04_paare.csv")); PN[, spender := WN$spender[match(ad0, WN$probe)]]
FOL <- WN[follikel_verdacht == TRUE, probe]
R <- rbind(kontr("NK/T", "Hauptanalyse", copy(WN), copy(PN), FN, gN), kontr("NK/T", "ohne Follikel-Verdacht", copy(WN[!(probe %in% FOL)]), copy(PN[!(ad0 %in% FOL) & !(ad1 %in% FOL)]), FN, gN))
KPM <- fread(file.path(fap_stage("mac_spigelman"), "MSP_01_klinik_je_spender.csv"), colClasses = list(character = "spender")); gM <- setNames(KPM$P2_stadium_III_IV, KPM$spender)
WM <- fread(file.path(MAN, "MAN_01_je_probe.csv"), colClasses = list(character = "spender"))[kleine_probe == FALSE]
FM <- fread(file.path(MAN, "MAN_01_kennwerte_familien.csv"))[grepl("^(FA|FB|FC Subsets \\(robust\\))", familie)]
PM <- fread(file.path(MAN, "MAN_01_paare.csv"), colClasses = list(character = "spender"))
R <- rbind(R, kontr("MAC", "Hauptanalyse", copy(WM), copy(PM), FM, gM))
R[, istI := kontrast == "I"]; R[!is.na(p), q_bh := p.adjust(p, "BH"), by = .(panel, variante, familie, metrik, istI)]
Py <- fread(file.path(H, "SG_01_kontraste.csv")); Py[, kontrast := sub(" .*", "", kontrast)]
m <- merge(R, Py, by = c("panel", "variante", "kennwert", "kontrast"))
dp <- max(abs(m$p.x - m$p.y), na.rm = TRUE); dq <- max(abs(m$q_bh.x - m$q_bh.y), na.rm = TRUE); de <- max(abs(m$effekt.x - m$effekt.y), na.rm = TRUE)
ok <- nrow(m) == nrow(Py) && nrow(R) == nrow(Py) && dp < 1e-9 && dq < 1e-9 && de < 1e-12 && all(is.na(m$p.x) == is.na(m$p.y)) && all(m$n1.x == m$n1.y)
cat(sprintf("SG_01: %d/%d rows; max |Δp| %.1e, |Δq| %.1e, |Δeffekt| %.1e\n", nrow(m), nrow(Py), dp, dq, de)); cat(if (isTRUE(ok)) "CHECK PASSED\n" else "CHECK FAILED\n"); if (!isTRUE(ok)) quit(status = 1)
