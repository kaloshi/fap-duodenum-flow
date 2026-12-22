# SP_R14 - independent check of SP_14: FCS reading (flowCore), groups G1-G4/S_DP/S_94/Q1/Q2,
# inputs from SP_00; Spigelman from the xlsx (readxl). Tests B and C; compared with Python.
suppressMessages({ library(flowCore); library(data.table); library(readxl) })
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R")); H <- fap_stage("nkt_spigelman")
setwd(fap_stage("nkt_spigelman"))
V <- FAP_DATA; A <- fap_stage("nkt_spigelman_input"); MIN <- 30
Z <- fread(file.path(A, "AN_08_zellen_sublinie.csv.gz"))
IE <- fread(file.path(A, "AN_24_je_probe.csv"), colClasses = list(character = "spender")); IE[, spender := formatC(as.integer(spender), width = 4, flag = "0")]
SW <- fread(file.path(A, "AN_24_gmm_schwellen.csv")); P2 <- fread(file.path(A, "AN_02_proben.csv"))
K <- as.data.table(read_excel(fap_ref("CLINICAL_XLSX"), sheet = "Spigelman", skip = 1, col_types = "text", .name_repair = "minimal"))
K <- K[!is.na(ID)]; num <- function(x) suppressWarnings(as.numeric(x))
KP <- data.table(spender = formatC(as.integer(K$ID), width = 4, flag = "0"), P1_summe = num(K[["Summe (ohne Papille)"]]),
                 P5_anzahl_polypen = num(K[["Anzahl Duodenalpolypen"]]), P6_groesse_mm = num(K[["Größe max. (mm)"]]))
NAME <- c(G1 = "G1 CD94+ CD39+ CD103high (IE-TRM)", G2 = "G2 CD94− CD39+ CD103high", G3 = "G3 CD94+ übrige", G4 = "G4 CD94− übrige",
          S_DP = "S_DP CD39+ CD103high gesamt", S_94 = "S_94 CD94+ gesamt", Q1 = "Q1 % CD94+ unter CD39+ CD103high", Q2 = "Q2 % CD39+ CD103high unter CD94+")
rd <- function(f) exprs(read.FCS(f, transformation = FALSE, truncate_max_range = FALSE, emptyValue = FALSE))
rows <- list()
for (i in seq_len(nrow(IE))) {
  p <- IE[i]; w <- P2[probe == p$probe, well]; z <- Z[probe == p$probe & sublinie == "CD8 Trm"]
  F <- rd(Sys.glob(file.path(V, sprintf("NK_Run_%d_entmischt", p$run), "FCS", "FINAL_K", paste0(w, " *.fcs")))[1])[z$ev + 1L, , drop = FALSE]
  s <- SW[run == p$run]
  a94 <- asinh(F[, "CD94"] / 6000) > s$CD94_schwelle
  adp <- asinh(F[, "CD39"] / 6000) > s$CD39_schwelle & asinh(F[, "CD103"] / 6000) > s$CD103_schwelle
  g <- c(G1 = sum(a94 & adp), G2 = sum(!a94 & adp), G3 = sum(a94 & !adp), G4 = sum(!a94 & !adp)); g <- c(g, S_DP = g[["G1"]] + g[["G2"]], S_94 = g[["G1"]] + g[["G3"]])
  nt <- nrow(z); L2 <- P2[probe == p$probe, n_gate - n_artefakt]
  r <- data.table(probe = p$probe, spender = p$spender, gewebe = p$gewebe, n_trm = nt)
  for (k in names(g)) { r[[paste0("trm_", k)]] <- if (nt >= MIN) 100 * g[[k]] / nt else NA_real_; r[[paste0("lym_", k)]] <- if (nt >= MIN) 100 * g[[k]] / L2 else NA_real_ }
  r$quo_Q1 <- if (g[["S_DP"]] >= MIN) 100 * g[["G1"]] / g[["S_DP"]] else NA_real_
  r$quo_Q2 <- if (g[["S_94"]] >= MIN) 100 * g[["G1"]] / g[["S_94"]] else NA_real_
  rows[[i]] <- r
}
D <- rbindlist(rows)
KW <- rbind(data.table(bezug = "% der CD8 TRM", sp = paste0("trm_", c("G1", "G2", "G3", "G4", "S_DP", "S_94")), g = c("G1", "G2", "G3", "G4", "S_DP", "S_94")),
            data.table(bezug = "% aller Lymphozyten", sp = paste0("lym_", c("G1", "G2", "G3", "G4", "S_DP", "S_94")), g = c("G1", "G2", "G3", "G4", "S_DP", "S_94")),
            data.table(bezug = "Quotient", sp = c("quo_Q1", "quo_Q2"), g = c("Q1", "Q2")))
wx <- function(b, a) { d <- b - a; if (all(d == 0)) return(1); suppressWarnings(wilcox.test(b, a, paired = TRUE, exact = (length(d) < 50 && !any(d == 0) && !any(duplicated(abs(d)))), correct = TRUE)$p.value) }
PA <- fread(file.path(A, "AN_04_paare.csv"))
RB <- rbindlist(lapply(seq_len(nrow(KW)), function(j) { k <- KW[j]; v <- D[[k$sp]]
  x <- na.omit(data.table(n0 = v[match(PA$ad0, D$probe)], n1 = v[match(PA$ad1, D$probe)])); if (nrow(x) < 6) return(NULL)
  data.table(bezug = k$bezug, kennwert = NAME[[k$g]], n_R = nrow(x), hoeher_R = sum(x$n1 > x$n0), p_R = wx(x$n1, x$n0)) }))
RB[, q_R := p.adjust(p_R, "BH"), by = bezug]
te <- function(y, x) { ok <- is.finite(y) & is.finite(x); y <- y[ok]; x <- x[ok]; if (length(y) < 10 || diff(range(y)) == 0) return(NULL)
  ct <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE)); list(n = length(y), e = unname(ct$estimate), p = ct$p.value) }
erg <- list()
for (j in seq_len(nrow(KW))) { k <- KW[j]
  d <- D[is.finite(get(k$sp)), .(v = mean(get(k$sp))), by = .(spender, gewebe)]; w <- dcast(d, spender ~ gewebe, value.var = "v")
  reihen <- list(normal = w[!is.na(normal), .(spender, v = round(normal, 9))], Adenom = w[!is.na(Adenom), .(spender, v = round(Adenom, 9))],
                 "Δ Adenom − normal" = w[!is.na(normal) & !is.na(Adenom), .(spender, v = round(Adenom - normal, 9))])
  for (gw in names(reihen)) { s <- merge(reihen[[gw]], KP, by = "spender")
    for (pa in c("P1_summe", "P5_anzahl_polypen", "P6_groesse_mm")) { r <- te(s$v, s[[pa]]); if (is.null(r)) next
      s2 <- s[P1_summe > 0]; r2 <- te(s2$v, s2[[pa]])
      erg[[length(erg) + 1]] <- data.table(gewebe = gw, bezug = k$bezug, kennwert = NAME[[k$g]], parameter = pa, n_R = r$n, rho_R = r$e, p_R = r$p, p0_R = if (is.null(r2)) NA_real_ else r2$p) } } }
RC <- rbindlist(erg); RC[, q_R := p.adjust(p_R, "BH"), by = .(gewebe, parameter, bezug)]
mx <- function(a, b) { if (all(is.na(a) == is.na(b))) max(abs(a - b), na.rm = TRUE) else Inf }
Py <- fread(file.path(H, "SP_14_je_probe.csv")); M <- merge(D, Py, by = "probe", suffixes = c("_R", "_P"))
cat(sprintf("per sample: R %d, Python %d, shared %d\n", nrow(D), nrow(Py), nrow(M)))
for (c in c(paste0("trm_", c("G1", "G2", "G3", "G4", "S_DP", "S_94")), paste0("lym_", c("G1", "G2", "G3", "G4", "S_DP", "S_94")), "quo_Q1", "quo_Q2")) { fap_same(c, M[[paste0(c, "_R")]], M[[paste0(c, "_P")]])
  cat(sprintf("  %s max |Δ| %.1e\n", c, mx(M[[paste0(c, "_R")]], M[[paste0(c, "_P")]]))) }
PB <- fread(file.path(H, "SP_14_B_adenom_vs_normal.csv")); MB <- merge(RB, PB, by = c("bezug", "kennwert"))
cat(sprintf("B: R %d, Python %d, shared %d; n equal %s; higher equal %s; p max |Δ| %.1e; q max |Δ| %.1e\n", nrow(RB), nrow(PB), nrow(MB),
            all(MB$n_R == MB$n_paare), all(MB$hoeher_R == MB$adenom_hoeher), mx(MB$p_R, MB$p), mx(MB$q_R, MB$q_bh)))
PC <- fread(file.path(H, "SP_14_C_spigelman.csv")); MC <- merge(RC, PC, by = c("gewebe", "bezug", "kennwert", "parameter"))
cat(sprintf("C: R %d, Python %d, shared %d; n equal %s; rho max |Δ| %.1e; p max |Δ| %.1e; p without Spigelman 0 max |Δ| %.1e; q max |Δ| %.1e; p<0.05 equal %d/%d\n",
            nrow(RC), nrow(PC), nrow(MC), all(MC$n_R == MC$n), mx(MC$rho_R, MC$rho), mx(MC$p_R, MC$p), mx(MC$p0_R, MC$p_ohne_spigelman0), mx(MC$q_R, MC$q_bh),
            sum((MC$p_R < .05) == (MC$p < .05)), nrow(MC)))
fap_rows("samples", nrow(D), nrow(Py), nrow(M)); fap_rows("B", nrow(RB), nrow(PB), nrow(MB)); fap_rows("C", nrow(RC), nrow(PC), nrow(MC)); fap_same("B n", MB$n_R, MB$n_paare, 0); fap_same("B higher", MB$hoeher_R, MB$adenom_hoeher, 0)
fap_same("B p", MB$p_R, MB$p); fap_same("B q", MB$q_R, MB$q_bh); fap_same("C n", MC$n_R, MC$n, 0); fap_same("C rho", MC$rho_R, MC$rho); fap_same("C p", MC$p_R, MC$p); fap_same("C p without sum 0", MC$p0_R, MC$p_ohne_spigelman0); fap_same("C q", MC$q_R, MC$q_bh)
fap_finish()
