# MAN_R01 - independent R check of MAN_01: readouts from MS_10_je_probe (weighted/unweighted, denominator rules), pairs, Wilcoxon, r_rb, bootstrap interval, BH,
# run dominance from MS_10_zellen. Usage: Rscript MAN_R01_check.R
suppressMessages(library(data.table))
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R")); H <- fap_stage("mac_adenoma"); S2 <- fap_stage("mac_stage2")
setwd(fap_stage("mac_adenoma"))
ok_all <- TRUE; chk <- function(n, c) { cat(sprintf("%-64s %s\n", n, if (isTRUE(c)) "OK" else "ERROR")); if (!isTRUE(c)) ok_all <<- FALSE }
PR <- fread(file.path(fap_stage("mac_spigelman"), "MSP_01_proben.csv"), colClasses = list(character = "spender"))
KP <- fread(file.path(fap_stage("mac_spigelman"), "MSP_01_klinik_je_spender.csv"), colClasses = list(character = "spender"))
D <- fread(file.path(S2, "MS_10_je_probe.csv"), na.strings = ""); D[is.na(subset), subset := ""]
D <- D[probe %in% PR$probe]  # included samples only
ZU <- fread(file.path(S2, "MS_10_zuordnung_feincluster.csv")); eb <- ZU[, .(ebene = ebene[1]), by = subset]
hl <- D[ebene_tabelle == "hauptlinie"]; kn <- dcast(hl[, .(n = sum(n_roh)), by = .(probe, komp)], probe ~ komp, value.var = "n", fill = 0)
mak <- hl[hauptlinie == "Macrophages", .(probe, nm = n_roh)]; rg <- hl[, .(rg = sum(n_roh)), by = probe]
K <- list(); add <- function(k, fam, d) K[[k]] <<- list(fam = fam, d = d)
for (h in c("B cells", "Plasma cells", "Macrophages", "Dendritic cells", "CD11b+CD24+ HLA-DR-lo, SSC hoch (Eos-Verdacht)", "Granulocytes", "NK/T")) {
  g <- merge(hl[hauptlinie == h], rg, by = "probe"); add(paste0(h, " (% Leukozyten)"), "FA Hauptlinien", g[, .(probe, v = pct_leukozyten, vu = 100 * n_roh / rg)]) }
for (x in list(c("Plasma cells", "B"), c("Macrophages", "Myeloid"))) { g <- merge(hl[hauptlinie == x[1]], kn[, c("probe", x[2]), with = FALSE], by = "probe"); nn <- g[[x[2]]]
  add(sprintf("%s / Kompartiment %s (%%)", x[1], x[2]), "FB Verhältnisse", g[, .(probe, v = fifelse(nn >= 20, pct_kompartiment, NA_real_), vu = fifelse(nn >= 20, 100 * n_roh / nn, NA_real_))]) }
su <- merge(D[ebene_tabelle == "subset" & subset %in% eb$subset], eb, by = "subset")
for (s in unique(su$subset)) { g <- su[subset == s]; h <- g$hauptlinie[1]; kk <- g$komp[1]; fam <- if (startsWith(g$ebene[1], "robust")) "FC Subsets (robust)" else "FC* Subsets (beschreibend)"
  g <- merge(merge(g, rg, by = "probe"), kn[, c("probe", kk), with = FALSE], by = "probe"); nn <- g[[kk]]
  add(sprintf("%s | %s (%% Leukozyten)", h, s), fam, g[, .(probe, v = pct_leukozyten, vu = 100 * n_roh / rg)])
  add(sprintf("%s | %s (%% Kompartiment)", h, s), fam, g[, .(probe, v = fifelse(nn >= 20, pct_kompartiment, NA_real_), vu = fifelse(nn >= 20, 100 * n_roh / nn, NA_real_))])
  if (h == "Macrophages") { g <- merge(g, mak, by = "probe"); add(sprintf("%s | %s (%% Makrophagen)", h, s), fam, g[, .(probe, v = fifelse(nm >= 20, pct_makrophagen, NA_real_), vu = fifelse(nm >= 20, 100 * n_roh / nm, NA_real_))]) } }
Py <- fread(file.path(H, "MAN_01_je_probe.csv")); setkey(Py, probe)
mx <- max(sapply(names(K), function(k) { d <- K[[k]]$d; max(abs(c(d$v - Py[d$probe][[k]], d$vu - Py[d$probe][[paste0(k, " [ungewichtet]")]])), na.rm = TRUE) }))
nas <- all(sapply(names(K), function(k) { d <- K[[k]]$d; all(is.na(d$v) == is.na(Py[d$probe][[k]])) }))
chk(sprintf("readouts per sample: %d readouts, max |Δ| %.1e, NA pattern equal", length(K), mx), mx < 1e-9 && nas && length(K) == nrow(fread(file.path(H, "MAN_01_kennwerte_familien.csv"))))
ok <- PR[kleine_probe == FALSE]; pa <- dcast(ok, spender ~ ad, value.var = "probe")[!is.na(Ad0) & !is.na(Ad1)]
PAA <- pa[, .(spender, ad0 = Ad0, ad1 = Ad1)]; PAM <- PAA
chk(sprintf("Paare: Haupt %d, excluded donors not contained", nrow(PAM)), !any(fap_pad(PAM$spender) %in% fap_excluded_donors()) && !any(fap_pad(PR$spender) %in% fap_excluded_donors()))
U <- as.matrix(fread(file.path(H, "MAN_bootstrap_U.csv")))
rrb <- function(d) { d <- d[d != 0]; if (!length(d)) return(NA_real_); r <- rank(abs(d)); (sum(r[d > 0]) - sum(r[d < 0])) / sum(r) }
wx <- function(b, a) { d <- b - a; dz <- d[d != 0]; if (!length(dz)) return(1); ex <- length(dz) < 50 && !any(duplicated(rank(abs(dz)))) && length(dz) == length(d)
  suppressWarnings(wilcox.test(b, a, paired = TRUE, exact = ex, correct = TRUE)$p.value) }
RR <- list()
for (vv in list(list("Hauptanalyse", PAM, "v"), list("ungewichtet", PAM, "vu"))) for (k in names(K)) {
  d <- K[[k]]$d; x <- setNames(d[[vv[[3]]]], d$probe); a <- x[vv[[2]]$ad0]; b <- x[vv[[2]]$ad1]; m <- is.finite(a) & is.finite(b); a <- a[m]; b <- b[m]; n <- length(a); dd <- b - a
  bt <- if (n) sapply(1:nrow(U), function(i) rrb(dd[floor(U[i, 1:n] * n) + 1])) else NA
  RR[[length(RR) + 1]] <- data.table(variante = vv[[1]], kennwert = k, familie = K[[k]]$fam, n_paare = n, r_rb = rrb(dd), ki_unten = if (n) unname(quantile(bt, .025, na.rm = TRUE)) else NA,
                                     ki_oben = if (n) unname(quantile(bt, .975, na.rm = TRUE)) else NA, p = if (n >= 5) wx(b, a) else NA_real_) }
RR <- rbindlist(RR); FM <- fread(file.path(H, "MAN_01_kennwerte_familien.csv")); RR <- merge(RR, FM[, .(kennwert, metrik)], by = "kennwert")
RR[!is.na(p), q_bh := p.adjust(p, "BH"), by = .(variante, familie, metrik)]
P1 <- fread(file.path(H, "MAN_01_adenom_normal.csv"))[variante != "PC inkl. CD45-neg. Verdacht"]; m <- merge(RR, P1, by = c("variante", "kennwert"))
dp <- max(abs(m$p.x - m$p.y), na.rm = TRUE); dq <- max(abs(m$q_bh.x - m$q_bh.y), na.rm = TRUE); dk <- max(abs(c(m$r_rb.x - m$r_rb.y, m$ki_unten.x - m$ki_unten.y, m$ki_oben.x - m$ki_oben.y)), na.rm = TRUE)
chk(sprintf("tests: %d/%d rows, max |Δp| %.1e, |Δq| %.1e, |Δr/CI| %.1e", nrow(m), nrow(P1), dp, dq, dk), nrow(m) == nrow(P1) && dp < 1e-9 && dq < 1e-9 && dk < 1e-12 && all(m$n_paare.x == m$n_paare.y))
Z <- fread(file.path(S2, "MS_10_zellen.csv.gz"), select = c("run", "gewicht", "subset")); rd <- Z[, .(g = sum(gewicht)), by = .(subset, run)][, .(mx = 100 * max(g) / sum(g)), by = subset]
RD <- fread(file.path(H, "MAN_01_run_dominanz.csv")); mr <- merge(rd, RD, by = "subset")
chk(sprintf("Run-Dominanz: %d Subsets, max |Δ| %.1e", nrow(mr), max(abs(mr$mx - mr$max_run_anteil_pct))), nrow(mr) == nrow(RD) && max(abs(mr$mx - mr$max_run_anteil_pct)) < 1e-9)
cat(if (ok_all) "CHECK PASSED\n" else "CHECK FAILED\n"); if (!ok_all) quit(status = 1)
