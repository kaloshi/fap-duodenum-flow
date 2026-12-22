# SP_R11 - independent check of SP_11: FCS reading (flowCore), IE-TRM with the mixture thresholds of AN_24,
# Inputs from SP_00 (stage nkt_spigelman_input).
# medians per sample and population, z-scores, tests Z2/Z3/Z4 and run diagnostics; Spigelman from the xlsx (readxl). Compared with Python.
suppressMessages({ library(flowCore); library(data.table); library(readxl) })
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R")); H <- fap_stage("nkt_spigelman")
setwd(fap_stage("nkt_spigelman"))
V <- FAP_DATA; A <- fap_stage("nkt_spigelman_input")
MK <- rownames(read.csv(file.path(fap_ref("NKT_SPECTRA_DIR"), "G2P2.csv"), row.names = 1, check.names = FALSE))
MARK <- setdiff(MK, c("Lineage", "Viability", "NKp80", "CD45")); FOXM <- c("FOXP3", "CXCR5", "CD223", "GranzymeB"); IDENT <- c("CD3", "CD4", "CD8a", "TCRgd", "CD45RA", "CD45RO", "CD69", "CD103", "CD94", "CD39"); FUNK <- setdiff(MARK, IDENT); MIN <- 30
SUBL <- c("gd T", "CD4 CD45RA+RO-", "CD4 Gedaechtnis", "CD4 Trm CD103+", "Treg", "CD8 CD45RA+RO-", "CD8 CD69-", "CD8 CD69+ CD103-", "CD8 Trm",
          "IEL-artige T (CD8dim/CD8-)", "NK", "ILC2 (CRTH2+)", "ILC3 NKp44+", "ILC NKp44- (ILC1/ILC3 NKp44-)")
POPS <- c("IE-TRM", "Nicht-IE CD8 TRM", SUBL); TRM3 <- c("IE-TRM", "Nicht-IE CD8 TRM", "CD8 Trm")
FOX <- scan(file.path(A, "AN_01b_foxp3_proben.txt"), what = "", quiet = TRUE)
Z <- fread(file.path(A, "AN_08_zellen_sublinie.csv.gz"))
IE <- fread(file.path(A, "AN_24_je_probe.csv"), colClasses = list(character = "spender")); IE[, spender := formatC(as.integer(spender), width = 4, flag = "0")]
SW <- fread(file.path(A, "AN_24_gmm_schwellen.csv")); P2 <- fread(file.path(A, "AN_02_proben.csv")); PA <- fread(file.path(A, "AN_04_paare.csv"))
K0 <- as.data.table(read_excel(fap_ref("CLINICAL_XLSX"), sheet = "Spigelman", skip = 1, col_types = "text", .name_repair = "minimal"))
K0 <- K0[!is.na(ID)]; num <- function(x) suppressWarnings(as.numeric(x))
KP <- data.table(spender = formatC(as.integer(K0$ID), width = 4, flag = "0"), P1_summe = num(K0[["Summe (ohne Papille)"]]), P5_anzahl_polypen = num(K0[["Anzahl Duodenalpolypen"]]))
rd <- function(f) exprs(read.FCS(f, transformation = FALSE, truncate_max_range = FALSE, emptyValue = FALSE))
rows <- list()
for (i in seq_len(nrow(IE))) {
  p <- IE[i]; w <- P2[probe == p$probe, well]; z <- Z[probe == p$probe]
  F <- rd(Sys.glob(file.path(V, sprintf("NK_Run_%d_entmischt", p$run), "FCS", "FINAL_K", paste0(w, " *.fcs")))[1])[z$ev + 1L, , drop = FALSE]
  X <- asinh(F[, MARK, drop = FALSE] / 6000); s <- SW[run == p$run]
  trm <- z$sublinie == "CD8 Trm"
  ie <- trm & X[, "CD94"] > s$CD94_schwelle & X[, "CD39"] > s$CD39_schwelle & X[, "CD103"] > s$CD103_schwelle
  msk <- list("IE-TRM" = ie, "Nicht-IE CD8 TRM" = trm & !ie)
  for (k in SUBL) msk[[k]] <- z$sublinie == k
  for (pp in names(msk)) { n <- sum(msk[[pp]]); if (n < MIN) next
    med <- apply(X[msk[[pp]], , drop = FALSE], 2, median)
    rows[[length(rows) + 1]] <- data.table(probe = p$probe, run = p$run, spender = p$spender, gewebe = p$gewebe, population = pp, n = n, t(med)) }
}
K <- rbindlist(rows)
for (m in FOXM) K[probe %in% FOX, (m) := NA_real_]
zs <- function(x) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
wx <- function(b, a) { d <- b - a; if (all(d == 0)) return(1); suppressWarnings(wilcox.test(b, a, paired = TRUE, exact = (length(d) < 50 && !any(d == 0) && !any(duplicated(abs(d)))), correct = TRUE)$p.value) }
# Z1
Z1 <- rbindlist(lapply(c("normal", "Adenom"), function(gw) { g <- K[gewebe == gw, lapply(.SD, median, na.rm = TRUE), by = population, .SDcols = MARK]
  g <- g[match(POPS, population)]; rbindlist(lapply(MARK, function(m) data.table(gewebe = gw, population = POPS, marker = m, median_R = g[[m]], z_R = zs(g[[m]])))) }))
# Z2
Z2 <- rbindlist(lapply(c("normal", "Adenom"), function(gw) rbindlist(lapply(MARK, function(m) {
  a <- K[population == "IE-TRM" & gewebe == gw, .(probe, ie = get(m))]; b <- K[population == "Nicht-IE CD8 TRM" & gewebe == gw, .(probe, nie = get(m))]
  d <- na.omit(merge(a, b, by = "probe")); s_ <- sd(c(d$ie, d$nie))
  data.table(gewebe = gw, marker = m, n_R = nrow(d), dz_R = median((d$ie - d$nie) / s_), p_R = wx(d$ie, d$nie)) }))))
Z2[, q_R := NA_real_]; Z2[!(marker %in% IDENT), q_R := p.adjust(p_R, "BH"), by = gewebe]
# Z3
Z3 <- rbindlist(lapply(TRM3, function(pp) rbindlist(lapply(MARK, function(m) {
  d0 <- K[population == pp, .(probe, v = get(m))]; x <- na.omit(data.table(n0 = d0$v[match(PA$ad0, d0$probe)], n1 = d0$v[match(PA$ad1, d0$probe)]))
  data.table(population = pp, marker = m, n_R = nrow(x), dz_R = median((x$n1 - x$n0) / sd(d0$v, na.rm = TRUE)), p_R = wx(x$n1, x$n0)) }))))
Z3[, q_R := NA_real_]; Z3[!(marker %in% IDENT), q_R := p.adjust(p_R, "BH"), by = population]
# Z4
erg <- list()
for (pp in TRM3) for (m in MARK) {
  d <- K[population == pp & is.finite(get(m)), .(v = mean(get(m))), by = .(spender, gewebe)]; w <- dcast(d, spender ~ gewebe, value.var = "v")
  reihen <- list(normal = w[!is.na(normal), .(spender, v = normal)], Adenom = w[!is.na(Adenom), .(spender, v = Adenom)],
                 "Δ Adenom − normal" = w[!is.na(normal) & !is.na(Adenom), .(spender, v = Adenom - normal)])
  for (gw in names(reihen)) { s <- merge(reihen[[gw]], KP, by = "spender"); s[, v := round(v, 12)]
    for (pa in c("P1_summe", "P5_anzahl_polypen")) { ok <- is.finite(s[[pa]]); y <- s$v[ok]; x <- s[[pa]][ok]
      if (length(y) < 10 || diff(range(y)) == 0) next
      ct <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE)); k0 <- s$P1_summe[ok] > 0
      c2 <- suppressWarnings(cor.test(x[k0], y[k0], method = "spearman", exact = FALSE))
      erg[[length(erg) + 1]] <- data.table(gewebe = gw, population = pp, marker = m, parameter = pa, n_R = length(y), rho_R = unname(ct$estimate), p_R = ct$p.value, p0_R = c2$p.value) } }
}
Z4 <- rbindlist(erg); Z4[, q_R := NA_real_]; Z4[!(marker %in% IDENT), q_R := p.adjust(p_R, "BH"), by = .(gewebe, parameter)]
# Run
RU <- rbindlist(lapply(split(K[population %in% TRM3], by = c("gewebe", "population")), function(g) rbindlist(lapply(MARK, function(m) {
  gg <- g[is.finite(get(m))]; if (uniqueN(gg$run) < 2) return(NULL)
  data.table(gewebe = gg$gewebe[1], population = gg$population[1], marker = m, p_run_R = kruskal.test(gg[[m]], factor(gg$run))$p.value) }))))
# NK-Score
NKS <- list("NK-Score" = c("CD56", "NKp44", "GranzymeB"), "NK-Score+" = c("CD56", "NKp44", "GranzymeB", "CD49a"))
RF <- K[population %in% c("IE-TRM", "Nicht-IE CD8 TRM")]
S <- K[population %in% TRM3, .(probe, spender, gewebe, population)]
for (sc in names(NKS)) { zm <- sapply(NKS[[sc]], function(m) (K[population %in% TRM3][[m]] - mean(RF[[m]], na.rm = TRUE)) / sd(RF[[m]], na.rm = TRUE)); S[[sc]] <- rowMeans(zm) }
S1 <- rbindlist(lapply(c("normal", "Adenom"), function(gw) rbindlist(lapply(names(NKS), function(sc) {
  d <- na.omit(merge(S[population == "IE-TRM" & gewebe == gw, .(probe, ie = get(sc))], S[population == "Nicht-IE CD8 TRM" & gewebe == gw, .(probe, nie = get(sc))], by = "probe"))
  data.table(gewebe = gw, score = sc, n_R = nrow(d), d_R = median(d$ie - d$nie), p_R = wx(d$ie, d$nie)) }))))
S1[, q_R := p.adjust(p_R, "BH")]
S2 <- rbindlist(lapply(TRM3, function(pp) rbindlist(lapply(names(NKS), function(sc) { d0 <- S[population == pp, .(probe, v = get(sc))]
  x <- na.omit(data.table(n0 = d0$v[match(PA$ad0, d0$probe)], n1 = d0$v[match(PA$ad1, d0$probe)]))
  data.table(population = pp, score = sc, n_R = nrow(x), d_R = median(x$n1 - x$n0), p_R = wx(x$n1, x$n0)) }))))
S2[, q_R := p.adjust(p_R, "BH")]
e3 <- list()
for (pp in TRM3) for (sc in names(NKS)) {
  d <- S[population == pp & is.finite(get(sc)), .(v = mean(get(sc))), by = .(spender, gewebe)]; w <- dcast(d, spender ~ gewebe, value.var = "v")
  reihen <- list(normal = w[!is.na(normal), .(spender, v = normal)], Adenom = w[!is.na(Adenom), .(spender, v = Adenom)],
                 "Δ Adenom − normal" = w[!is.na(normal) & !is.na(Adenom), .(spender, v = Adenom - normal)])
  for (gw in names(reihen)) { s <- merge(reihen[[gw]], KP, by = "spender"); s[, v := round(v, 12)]
    for (pa in c("P1_summe", "P5_anzahl_polypen")) { ok <- is.finite(s[[pa]]); y <- s$v[ok]; x <- s[[pa]][ok]; if (length(y) < 10) next
      ct <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE)); k0 <- s$P1_summe[ok] > 0
      c2 <- suppressWarnings(cor.test(x[k0], y[k0], method = "spearman", exact = FALSE))
      e3[[length(e3) + 1]] <- data.table(gewebe = gw, population = pp, score = sc, parameter = pa, n_R = length(y), rho_R = unname(ct$estimate), p_R = ct$p.value, p0_R = c2$p.value) } }
}
S3 <- rbindlist(e3); S3[, q_R := p.adjust(p_R, "BH"), by = .(gewebe, parameter)]
# Abgleich
Pk <- fread(file.path(H, "SP_11_kennwerte_je_probe.csv")); M <- merge(K, Pk, by = c("probe", "population"), suffixes = c("_R", "_py"))
dm <- max(sapply(MARK, function(m) max(abs(M[[paste0(m, "_R")]] - M[[paste0(m, "_py")]]), na.rm = TRUE)))
na_gl <- all(sapply(MARK, function(m) identical(is.na(M[[paste0(m, "_R")]]), is.na(M[[paste0(m, "_py")]]))))
cat(sprintf("readouts: R %d, Python %d, shared %d; n equal %d; max |Δ Median| %.2e; NA pattern equal %s\n", nrow(K), nrow(Pk), nrow(M), sum(M$n_R == M$n_py), dm, na_gl))
fap_rows("readouts", nrow(K), nrow(Pk), nrow(M)); fap_same("cell numbers", M$n_R, M$n_py, 0); for (m in MARK) fap_same(paste("median", m), M[[paste0(m, "_R")]], M[[paste0(m, "_py")]])
cmp <- function(R, f, keys, pairs, nm) { Py <- fread(file.path(H, f)); M <- merge(R, Py, by = keys)
  cat(sprintf("%s: R %d, Python %d, shared %d", nm, nrow(R), nrow(Py), nrow(M)))
  for (pr in pairs) { a <- M[[pr[1]]]; b <- M[[pr[2]]]; cat(sprintf("; %s max |Δ| %.1e (NA equal %s)", pr[2], max(abs(a - b), na.rm = TRUE), identical(is.na(a), is.na(b)))); fap_same(paste(nm, pr[2]), a, b) }
  fap_rows(nm, nrow(R), nrow(Py), nrow(M)); if ("p" %in% names(M)) cat(sprintf("; p<0.05 equal %d/%d", sum((M$p_R < .05) == (M$p < .05), na.rm = TRUE), sum(!is.na(M$p))))
  cat("\n") }
cmp(Z1, "SP_11_Z1_landkarte.csv", c("gewebe", "population", "marker"), list(c("median_R", "median"), c("z_R", "z")), "Z1 Landkarte")
cmp(Z2, "SP_11_Z2_ie_vs_nichtie.csv", c("gewebe", "marker"), list(c("n_R", "n"), c("dz_R", "median_dz"), c("p_R", "p"), c("q_R", "q_bh")), "Z2 IE vs Nicht-IE")
cmp(Z3, "SP_11_Z3_adenom_vs_normal.csv", c("population", "marker"), list(c("n_R", "n_paare"), c("dz_R", "median_dz"), c("p_R", "p"), c("q_R", "q_bh")), "Z3 Adenom vs normal")
cmp(Z4, "SP_11_Z4_spigelman.csv", c("gewebe", "population", "marker", "parameter"), list(c("n_R", "n"), c("rho_R", "rho"), c("p_R", "p"), c("p0_R", "p_ohne_spigelman0"), c("q_R", "q_bh")), "Z4 Spigelman")
cmp(RU, "SP_11_run_hinweis.csv", c("gewebe", "population", "marker"), list(c("p_run_R", "p_run")), "Run-Hinweis")
Ps <- fread(file.path(H, "SP_11_nk_score_je_probe.csv")); M <- merge(S, Ps, by = c("probe", "population"), suffixes = c("_R", "_py"))
fap_rows("NK score", nrow(S), nrow(Ps), nrow(M)); for (sc in names(NKS)) fap_same(sc, M[[paste0(sc, "_R")]], M[[paste0(sc, "_py")]])
for (sc in names(NKS)) cat(sprintf("%s per sample: %d, max |Δ| %.1e, NA equal %s\n", sc, nrow(M), max(abs(M[[paste0(sc, "_R")]] - M[[paste0(sc, "_py")]]), na.rm = TRUE), identical(is.na(M[[paste0(sc, "_R")]]), is.na(M[[paste0(sc, "_py")]]))))
cmp(S1, "SP_11_S1_nkscore_ie_vs_nichtie.csv", c("gewebe", "score"), list(c("n_R", "n"), c("d_R", "median_diff"), c("p_R", "p"), c("q_R", "q_bh")), "S1 NK-Score IE vs Nicht-IE")
cmp(S2, "SP_11_S2_nkscore_adenom_vs_normal.csv", c("population", "score"), list(c("n_R", "n_paare"), c("d_R", "median_diff"), c("p_R", "p"), c("q_R", "q_bh")), "S2 NK-Score Adenom vs normal")
cmp(S3, "SP_11_S3_nkscore_spigelman.csv", c("gewebe", "population", "score", "parameter"), list(c("n_R", "n"), c("rho_R", "rho"), c("p_R", "p"), c("p0_R", "p_ohne_spigelman0"), c("q_R", "q_bh")), "S3 NK-Score Spigelman")
fap_finish()
