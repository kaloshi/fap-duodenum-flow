# SP_R09 - independent check of SP_09: FCS reading (flowCore), thresholds from unstained samples (99.5 %, scatter window),
# Inputs from SP_00 (stage nkt_spigelman_input).
# IE-TRM with the mixture thresholds of AN_24, positivity, aggregation and tests A/B/C; Spigelman from the xlsx (readxl). Compared with Python.
suppressMessages({ library(flowCore); library(data.table); library(readxl) })
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R")); H <- fap_stage("nkt_spigelman")
setwd(fap_stage("nkt_spigelman"))
V <- FAP_DATA; A <- fap_stage("nkt_spigelman_input")
MK <- c("CD56", "CD94", "NKp44", "GranzymeB", "NKp80", "CD49a", "CD39", "CD103"); NK3 <- c("CD56", "NKp44", "GranzymeB")
TM <- c("CD56", "CD94", "NKp44", "GranzymeB", "CD49a"); MIN <- 30
FOX <- scan(file.path(A, "AN_01b_foxp3_proben.txt"), what = "", quiet = TRUE)
REF <- c("CD8 CD69-" = "CD8 CD69− (Referenz)", "gd T" = "γδ T (Referenz)", "IEL-artige T (CD8dim/CD8-)" = "IEL-artige T (Referenz)", "NK" = "NK CD3− (Referenz)")
Z <- fread(file.path(A, "AN_08_zellen_sublinie.csv.gz"))
IE <- fread(file.path(A, "AN_24_je_probe.csv"), colClasses = list(character = "spender")); IE[, spender := formatC(as.integer(spender), width = 4, flag = "0")]
SW <- fread(file.path(A, "AN_24_gmm_schwellen.csv")); P2 <- fread(file.path(A, "AN_02_proben.csv"))
K <- as.data.table(read_excel(fap_ref("CLINICAL_XLSX"), sheet = "Spigelman", skip = 1, col_types = "text", .name_repair = "minimal"))
K <- K[!is.na(ID)]; num <- function(x) suppressWarnings(as.numeric(x))
KP <- data.table(spender = formatC(as.integer(K$ID), width = 4, flag = "0"),
                 P1_summe = num(K[["Summe (ohne Papille)"]]), P2_stadium_III_IV = as.integer(K[["Stadium (ohne Papille)"]] %in% c("III", "IV")),
                 P3_summe_papille = num(K[["Summe inkl. Papille"]]), P4_max_score = num(K[["Max.-Score (berechnet o. Brief)"]]),
                 P5_anzahl_polypen = num(K[["Anzahl Duodenalpolypen"]]), P6_groesse_mm = num(K[["Größe max. (mm)"]]),
                 P7_papillenadenom = as.integer(!is.na(K[["Papille: Größe (mm)"]]) | !is.na(K[["Papille: Pkt. Histologie"]]) | !is.na(K[["Papille: Pkt. Dysplasie"]])))
PAR <- c(P1_summe = "spearman", P2_stadium_III_IV = "mw", P3_summe_papille = "spearman", P4_max_score = "spearman", P5_anzahl_polypen = "spearman", P6_groesse_mm = "spearman", P7_papillenadenom = "mw")
rd <- function(f) exprs(read.FCS(f, transformation = FALSE, truncate_max_range = FALSE, emptyValue = FALSE))
rows <- list()
for (i in seq_len(nrow(IE))) {
  p <- IE[i]; w <- P2[probe == p$probe, well]; E_ <- file.path(V, sprintf("NK_Run_%d_entmischt", p$run)); z <- Z[probe == p$probe]
  F <- rd(Sys.glob(file.path(E_, "FCS", "FINAL_K", paste0(w, " *.fcs")))[1])[z$ev + 1L, , drop = FALSE]
  U <- rd(Sys.glob(file.path(E_, "FCS_ungefaerbt_B", "FINAL_K", paste0("F", substring(w, 2), " *.fcs")))[1])
  fq <- quantile(F[, "FSC-A"], c(.025, .975)); sq <- quantile(F[, "SSC-A"], c(.025, .975))
  U <- U[U[, "FSC-A"] >= fq[1] & U[, "FSC-A"] <= fq[2] & U[, "SSC-A"] >= sq[1] & U[, "SSC-A"] <= sq[2], , drop = FALSE]
  th <- sapply(MK, function(m) unname(quantile(asinh(U[, m] / 6000), .995)))
  X <- asinh(F[, MK] / 6000); s <- SW[run == p$run]
  trm <- z$sublinie == "CD8 Trm"
  ie <- trm & X[, "CD94"] > s$CD94_schwelle & X[, "CD39"] > s$CD39_schwelle & X[, "CD103"] > s$CD103_schwelle
  pops <- list("IE-TRM" = ie, "Nicht-IE CD8 TRM" = trm & !ie, "CD8 Trm gesamt" = trm)
  for (k in names(REF)) pops[[REF[[k]]]] <- z$sublinie == k
  L2 <- P2[probe == p$probe, n_gate - n_artefakt]; fox <- p$probe %in% FOX
  for (pp in names(pops)) {
    msk <- pops[[pp]]; n <- sum(msk); r <- list(probe = p$probe, spender = p$spender, gewebe = p$gewebe, population = pp, n = n, L2 = L2)
    if (n >= MIN) {
      for (m in MK) {
        pos <- X[msk, m] > th[[m]]
        if (m == "GranzymeB" && fox) { r[[paste0("pct_", m)]] <- NA_real_; r[[paste0("npos_", m)]] <- NA_real_ } else {
          r[[paste0("pct_", m)]] <- 100 * mean(pos); r[[paste0("npos_", m)]] <- sum(pos) }
      }
      if (!fox) { k3 <- rowSums(sapply(NK3, function(m) X[msk, m] > th[[m]]), na.rm = FALSE)
        if (n == 1) k3 <- sum(X[msk, NK3] > th[NK3])
        r$pct_NK3_ge1 <- 100 * mean(k3 >= 1); r$pct_NK3_ge2 <- 100 * mean(k3 >= 2) }
    }
    rows[[length(rows) + 1]] <- as.data.table(r)
  }
}
D <- rbindlist(rows, fill = TRUE)
wx <- function(b, a) { d <- b - a; if (all(d == 0)) return(1); suppressWarnings(wilcox.test(b, a, paired = TRUE, exact = (length(d) < 50 && !any(d == 0) && !any(duplicated(abs(d)))), correct = TRUE)$p.value) }
# A
RA <- rbindlist(lapply(c("normal", "Adenom"), function(gw) rbindlist(lapply(c(TM, "NK3_ge1", "NK3_ge2"), function(m) {
  cc <- paste0("pct_", m); a <- D[population == "IE-TRM" & gewebe == gw, .(probe, ie = get(cc))]; b <- D[population == "Nicht-IE CD8 TRM" & gewebe == gw, .(probe, nie = get(cc))]
  d <- na.omit(merge(a, b, by = "probe")); if (nrow(d) < 6) return(NULL)
  data.table(gewebe = gw, marker = m, n_R = nrow(d), p_R = wx(d$ie, d$nie)) }))))
RA[, q_R := p.adjust(p_R, "BH"), by = gewebe]
# B
PA <- fread(file.path(A, "AN_04_paare.csv"))
RB <- rbindlist(lapply(c("IE-TRM", "Nicht-IE CD8 TRM", "CD8 Trm gesamt"), function(pp) rbindlist(lapply(c(TM, "NK3_ge1", "NK3_ge2"), function(m) {
  cc <- paste0("pct_", m); d0 <- D[population == pp, .(probe, v = get(cc))]
  x <- na.omit(data.table(n0 = d0$v[match(PA$ad0, d0$probe)], n1 = d0$v[match(PA$ad1, d0$probe)])); if (nrow(x) < 6) return(NULL)
  data.table(population = pp, marker = m, n_R = nrow(x), p_R = wx(x$n1, x$n0)) }))))
RB[, q_R := p.adjust(p_R, "BH"), by = population]
# C
te <- function(y, x, art) { ok <- is.finite(y) & is.finite(x); y <- y[ok]; x <- x[ok]
  if (art == "spearman") { if (length(y) < 10 || diff(range(y)) == 0) return(NULL)
    ct <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE)); return(list(n = length(y), e = unname(ct$estimate), p = ct$p.value)) }
  a <- y[x == 0]; b <- y[x == 1]; if (length(a) < 5 || length(b) < 5) return(NULL)
  list(n = length(y), e = median(b) - median(a), p = suppressWarnings(wilcox.test(b, a, exact = FALSE, correct = TRUE)$p.value)) }
erg <- list()
for (pp in c("IE-TRM", "Nicht-IE CD8 TRM", "CD8 Trm gesamt")) for (m in c(TM, "NK3_ge1")) for (bz in c("% der Population", "% aller Lymphozyten")) {
  if (bz == "% aller Lymphozyten" && !(m %in% TM)) next
  d <- D[population == pp]; d[, v := if (bz == "% der Population") get(paste0("pct_", m)) else 100 * get(paste0("npos_", m)) / L2]
  d <- d[is.finite(v), .(v = mean(v)), by = .(spender, gewebe)]
  w <- dcast(d, spender ~ gewebe, value.var = "v")
  reihen <- list()
  if ("normal" %in% names(w)) reihen[["normal"]] <- w[!is.na(normal), .(spender, v = round(normal, 9))]
  if ("Adenom" %in% names(w)) reihen[["Adenom"]] <- w[!is.na(Adenom), .(spender, v = round(Adenom, 9))]
  if (all(c("normal", "Adenom") %in% names(w))) reihen[["Δ Adenom − normal"]] <- w[!is.na(normal) & !is.na(Adenom), .(spender, v = round(Adenom - normal, 9))]
  for (gw in names(reihen)) { s <- merge(reihen[[gw]], KP, by = "spender")
    for (pa in names(PAR)) { r <- te(s$v, s[[pa]], PAR[[pa]])
      if (!is.null(r)) erg[[length(erg) + 1]] <- data.table(gewebe = gw, population = pp, marker = m, bezug = bz, parameter = pa, n_R = r$n, e_R = r$e, p_R = r$p) } }
}
RC <- rbindlist(erg); RC[, q_R := p.adjust(p_R, "BH"), by = .(gewebe, parameter, bezug)]
# Abgleich
cmp <- function(R, f, keys, nm) { Py <- fread(file.path(H, f)); M <- merge(R, Py, by = keys)
  ncol <- if ("n_paare" %in% names(M)) "n_paare" else "n"
  cat(sprintf("%s: R %d, Python %d, shared %d; n equal %d; max |Δp| %.1e; max |Δq| %.1e; p<0.05 equal %d; q<0.05 equal %d\n", nm, nrow(R), nrow(Py), nrow(M),
              sum(M$n_R == M[[ncol]]), max(abs(M$p_R - M$p)), max(abs(M$q_R - M$q_bh)), sum((M$p_R < .05) == (M$p < .05)), sum((M$q_R < .05) == (M$q_bh < .05))))
  fap_rows(nm, nrow(R), nrow(Py), nrow(M)); fap_same(paste(nm, "n"), M$n_R, M[[ncol]], 0); fap_same(paste(nm, "p"), M$p_R, M$p); fap_same(paste(nm, "q"), M$q_R, M$q_bh) }
Pd <- fread(file.path(H, "SP_09_je_probe.csv"))
M <- merge(D, Pd, by = c("probe", "population"), suffixes = c("_R", "_py"))
for (m in c(MK, "NK3_ge1", "NK3_ge2")) { a <- M[[paste0("pct_", m, "_R")]]; b <- M[[paste0("pct_", m, "_py")]]
  cat(sprintf("per sample %-10s: values %d, max |Δ| %.2e, NA equal %s\n", m, sum(is.finite(a)), max(abs(a - b), na.rm = TRUE), identical(is.na(a), is.na(b)))); fap_same(paste("per sample", m), a, b) }
cat(sprintf("cell numbers per sample × population equal: %d/%d\n", sum(M$n_R == M$n_py), nrow(M)))
cmp(RA, "SP_09_A_ie_vs_nichtie.csv", c("gewebe", "marker"), "A IE vs Nicht-IE")
cmp(RB, "SP_09_B_adenom_vs_normal.csv", c("population", "marker"), "B Adenom vs normal")
cmp(RC, "SP_09_C_spigelman.csv", c("gewebe", "population", "marker", "bezug", "parameter"), "C Spigelman")
Py <- fread(file.path(H, "SP_09_C_spigelman.csv")); M <- merge(RC, Py, by = c("gewebe", "population", "marker", "bezug", "parameter"))
cat(sprintf("C max |ΔEffekt| %.1e\n", max(abs(M$e_R - M$effekt))))
fap_same("C effect", M$e_R, M$effekt); NP <- merge(D, Pd, by = c("probe", "population"), suffixes = c("_R", "_py")); fap_rows("samples x populations", nrow(Pd), nrow(NP)); fap_same("cell numbers", NP$n_R, NP$n_py, 0)
fap_finish()
