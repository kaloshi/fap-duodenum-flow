# ADD_R01 - independent R check of ADD_01: assignment to the four cells from the stage tables, Kruskal-Wallis (stats), Dunn (rstatix::dunn_test, unadjusted),
# Cliff's delta, BCa interval (same random matrices), Benjamini-Hochberg per family (6 or 4 contrasts). Tolerance 1e-9.
suppressMessages({ library(data.table); library(rstatix) })
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R"))
AUS <- file.path(fap_stage("additional"), "four_groups")
ok_all <- TRUE; chk <- function(n, c) { cat(sprintf("%-80s %s\n", n, if (isTRUE(c)) "OK" else "ERROR")); if (!isTRUE(c)) ok_all <<- FALSE }
Py <- fread(file.path(AUS, "ADD_01_vierergruppen.csv"), colClasses = list(character = "kennwert"))
U1 <- as.matrix(fread(file.path(AUS, "ADD_01_bootstrap_U1.csv"), header = TRUE)); U2 <- as.matrix(fread(file.path(AUS, "ADD_01_bootstrap_U2.csv"), header = TRUE)); stopifnot(nrow(U1) == 2000, nrow(U2) == 2000)
KON <- data.table(k = c("K1", "K2", "K3", "K4", "D1", "D2"), z2 = c("Z2", "Z4", "Z3", "Z4", "Z4", "Z3"), z1 = c("Z1", "Z3", "Z1", "Z2", "Z1", "Z2"))
zuord <- function(W, stad) { s <- stad[W$spender]; W <- W[!is.na(s)]; s <- s[!is.na(s)]
  W[, zelle := fifelse(s == 0 & ad == "Ad0", "Z1", fifelse(s == 0 & ad == "Ad1", "Z2", fifelse(s == 1 & ad == "Ad0", "Z3", "Z4")))]; W }
DPy <- list(NKT = fread(file.path(AUS, "ADD_01_daten_NKT.csv"), colClasses = list(character = "spender")), MAC = fread(file.path(AUS, "ADD_01_daten_MAC.csv"), colClasses = list(character = "spender")))
KPM <- fread(file.path(fap_stage("mac_spigelman"), "MSP_01_klinik_je_spender.csv"), colClasses = list(character = "spender"))
  KPN <- fread(file.path(fap_stage("nkt_spigelman"), "SP_01_klinik_je_spender.csv"), colClasses = list(character = "spender"))
  DN <- zuord(fread(file.path(fap_stage("nkt_final"), "NF_01_je_probe.csv"), colClasses = list(character = "spender")), setNames(KPN$P2_stadium_III_IV, KPN$spender))
  DM <- zuord(fread(file.path(fap_stage("mac_adenoma"), "MAN_01_je_probe.csv"), colClasses = list(character = "spender"))[kleine_probe == FALSE],
              setNames(KPM$P2_stadium_III_IV, KPM$spender))
  for (pp in list(list("NK/T", DN, DPy$NKT), list("MAC", DM, DPy$MAC))) { x <- pp[[2]][order(probe)]; y <- pp[[3]][order(probe)]
    chk(sprintf("%s cell assignment R = Python (%d samples)", pp[[1]], nrow(x)), identical(x$probe, y$probe) && identical(x$zelle, y$zelle)) }
cliff <- function(y, x) sum(sign(outer(y, x, "-"))) / (length(y) * length(x))
bca <- function(y, x) { t0 <- cliff(y, x); n1 <- length(x); n2 <- length(y)
  ix <- floor(U1[, 1:n1, drop = FALSE] * n1) + 1; iy <- floor(U2[, 1:n2, drop = FALSE] * n2) + 1
  bt <- vapply(seq_len(nrow(U1)), function(b) cliff(y[iy[b, ]], x[ix[b, ]]), 0); pr <- mean(bt < t0)
  jk <- c(vapply(seq_len(n1), function(i) cliff(y, x[-i]), 0), vapply(seq_len(n2), function(i) cliff(y[-i], x), 0)); d <- mean(jk) - jk; den <- 6 * sum(d^2)^1.5
  if (pr <= 0 || pr >= 1 || den == 0) return(c(NA_real_, NA_real_))
  z0 <- qnorm(pr); aa <- sum(d^3) / den; zz <- qnorm(c(0.025, 0.975)); al <- pnorm(z0 + (z0 + zz) / (1 - aa * (z0 + zz))); unname(quantile(bt, al, type = 7)) }
pruef_var <- function(panel, var, D, kws) {
  out <- list()
  for (k in kws) { d <- D[!is.na(get(k)), .(zelle, v = as.numeric(get(k)))]; nz <- table(factor(d$zelle, levels = c("Z1", "Z2", "Z3", "Z4")))
    if (min(nz) < 5 || diff(range(d$v)) == 0) { out[[k]] <- data.table(kennwert = k, kontrast = KON$k, p_kruskal = NA_real_, p_dunn = NA_real_, cliffs_delta = NA_real_, ki_unten = NA_real_, ki_oben = NA_real_); next }
    pk <- kruskal.test(v ~ factor(zelle), data = d)$p.value
    dt <- as.data.table(dunn_test(d, v ~ zelle, p.adjust.method = "none"))
    pdn <- sapply(seq_len(nrow(KON)), function(i) dt[(group1 == KON$z1[i] & group2 == KON$z2[i]) | (group1 == KON$z2[i] & group2 == KON$z1[i]), p])
    cd <- sapply(seq_len(nrow(KON)), function(i) cliff(d[zelle == KON$z2[i], v], d[zelle == KON$z1[i], v]))
    ci <- t(sapply(seq_len(nrow(KON)), function(i) bca(d[zelle == KON$z2[i], v], d[zelle == KON$z1[i], v])))
    out[[k]] <- data.table(kennwert = k, kontrast = KON$k, p_kruskal = pk, p_dunn = pdn, cliffs_delta = cd, ki_unten = ci[, 1], ki_oben = ci[, 2]) }
  r <- rbindlist(out); r[, `:=`(panel = panel, variante = var)]; r }
FN <- fread(file.path(fap_stage("nkt_final"), "NF_01_kennwerte_familien.csv"))
FM <- fread(file.path(fap_stage("mac_adenoma"), "MAN_01_kennwerte_familien.csv"))[grepl("^(FA|FB|FC Subsets \\(robust\\))", familie)]
RR <- rbind(pruef_var("NK/T", "Hauptanalyse", DN, FN$kennwert),
            pruef_var("NK/T", "Sensitivität: ohne Follikel-Verdacht", DN[follikel_verdacht == FALSE], FN$kennwert))
RR <- rbind(RR, pruef_var("MAC", "Hauptanalyse", DM, FM$kennwert))
fam <- rbind(FN[, .(kennwert, familie, panel = "NK/T")], FM[, .(kennwert, familie, panel = "MAC")])
RR <- merge(RR, fam, by = c("panel", "kennwert"))
RR[!is.na(p_dunn), q6 := p.adjust(p_dunn, "BH"), by = .(panel, variante, familie)]
RR[!is.na(p_dunn) & startsWith(kontrast, "K"), q4 := p.adjust(p_dunn, "BH"), by = .(panel, variante, familie)]
RR[, kennwert := fap_rename_keys(kennwert)]; Py[, kennwert := fap_rename_keys(kennwert)]   # display names as in ADD_01
m <- merge(RR, Py, by = c("panel", "variante", "kennwert", "kontrast"), suffixes = c(".r", ".py"))
chk(sprintf("rows R %d = Python %d = shared %d", nrow(RR), nrow(Py), nrow(m)), nrow(RR) == nrow(Py) && nrow(m) == nrow(Py))
mx <- function(a, b) { ok <- !(is.na(a) & is.na(b)); if (any(is.na(a[ok]) | is.na(b[ok]))) return(Inf); if (!any(ok)) 0 else max(abs(a[ok] - b[ok])) }
for (c in list(c("p_kruskal.r", "p_kruskal.py"), c("p_dunn.r", "p_dunn.py"), c("cliffs_delta.r", "cliffs_delta.py"), c("ki_unten.r", "ki_unten.py"), c("ki_oben.r", "ki_oben.py"), c("q6", "q_BH_6"), c("q4", "q_BH_4"))) {
  d <- mx(m[[c[1]]], m[[c[2]]]); chk(sprintf("%s: max |Δ| %.1e", sub("\\.r$", "", c[1]), d), d < 1e-9) }
chk(sprintf("significant (q6 < 0.05) equal: %d", sum(m$q6 < 0.05, na.rm = TRUE)), identical(which(m$q6 < 0.05), which(m$q_BH_6 < 0.05)))
cat(if (ok_all) "ALL CHECKS PASSED\n" else "CHECK FAILED\n"); if (!ok_all) quit(status = 1)
