# ADD_R03 - independent R check of ADD_03: values per tissue rebuilt from the stage tables; Spearman (ranks, t approximation), Benjamini-Hochberg per
# panel x family x tissue, table A (median, range, wilcox.test), age vs Spigelman, partial Spearman correlation via lm on ranks. Tolerance 1e-9.
suppressPackageStartupMessages(library(data.table))
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R"))
QU <- file.path(fap_stage("additional"), "age")
f <- c(alter = "ADD_03_internal_age.csv", assoziation = "ADD_03_age_association.csv", konf = "ADD_03_spigelman_age_adjusted.csv", konf_werte = "ADD_03_internal_values.csv",
       ks = "ADD_03_age_vs_spigelman.csv", ta = "ADD_03_table_a_age.csv")
S <- lapply(f, function(x) fread(file.path(QU, x), colClasses = list(character = "sp")))
z4 <- function(x) formatC(as.integer(x), width = 4, flag = "0")
ok_all <- TRUE
chk <- function(txt, ok) { cat(sprintf("%-78s %s\n", txt, if (isTRUE(ok)) "OK" else "ERROR")); if (!isTRUE(ok)) ok_all <<- FALSE }
sp_rho <- function(x, y) { m <- is.finite(x) & is.finite(y); x <- x[m]; y <- y[m]; n <- length(y)
  if (n < 10 || diff(range(y)) == 0 || diff(range(x)) == 0) return(c(n = n, rho = NA, p = NA))
  r <- cor(rank(x), rank(y)); tt <- r * sqrt((n - 2) / (1 - r^2)); c(n = n, rho = r, p = 2 * pt(-abs(tt), n - 2)) }
AL <- S$alter; AL[, sp := z4(sp)]; setkey(AL, sp)
X <- as.data.table(readxl::read_excel(fap_ref("AGE_TABLE"), sheet = "Alter", col_types = "text"))[, .(sp = z4(Pseudonym_ID), a1 = as.numeric(Alter_bei_Entnahme_Jahre))]; setkey(X, sp)
chk("age table read independently = Python", all(X[J(AL$sp)]$a1 == AL$alter))
alter <- function(s, gw) AL[J(s)]$alter

# ---- data of the main analysis
NF <- fread(file.path(fap_stage("nkt_final"), "NF_01_je_probe.csv")); NF[, sp := z4(spender)]
FN <- fread(file.path(fap_stage("nkt_final"), "NF_01_kennwerte_familien.csv")); FN[, fam := familie]
PN <- fread(file.path(fap_stage("nkt_spigelman_input"), "AN_04_paare.csv")); PN[, sp := z4(spender)]
MW <- fread(file.path(fap_stage("mac_adenoma"), "MAN_01_je_probe.csv"), colClasses = list(character = "spender"))[kleine_probe == FALSE]; MW[, sp := z4(spender)]
FM <- fread(file.path(fap_stage("mac_adenoma"), "MAN_01_kennwerte_familien.csv")); FM[, fam := paste(familie, metrik, sep = " | ")]
PM <- fread(file.path(fap_stage("mac_adenoma"), "MAN_01_paare.csv"), colClasses = list(character = "spender")); PM[, sp := z4(spender)]
P <- list("NK/T" = list(W = NF, F = FN, PA = PN), "MAC" = list(W = MW, F = FM, PA = PM))
GEW <- c("normal", "Adenom", "Δ Adenom − normal")
R <- rbindlist(lapply(names(P), function(pn) { W <- P[[pn]]$W; setkey(W, probe); pa <- P[[pn]]$PA
  rbindlist(lapply(seq_len(nrow(P[[pn]]$F)), function(i) { kw <- P[[pn]]$F$kennwert[i]
    rbindlist(lapply(GEW, function(gw) {
      if (gw == "Δ Adenom − normal") { v <- round(W[J(pa$ad1)][[kw]] - W[J(pa$ad0)][[kw]], 9); s <- pa$sp } else { w <- W[ad == ifelse(gw == "normal", "Ad0", "Ad1")]; v <- w[[kw]]; s <- w$sp }
      m <- is.finite(v); r <- sp_rho(alter(s[m], gw), v[m])
      data.table(panel = pn, familie = P[[pn]]$F$fam[i], kennwert = kw, gewebe = gw, n = r[["n"]], rho = r[["rho"]], p = r[["p"]]) })) })) }))
R[, q_bh := p.adjust(p, "BH"), by = .(panel, familie, gewebe)]
PY <- S$assoziation; R[, kennwert := fap_rename_keys(kennwert)]
m <- merge(R, PY, by = c("panel", "kennwert", "gewebe"), suffixes = c("_r", "_py"))
chk(sprintf("association: rows R %d = Python %d = shared %d", nrow(R), nrow(PY), nrow(m)), nrow(R) == nrow(PY) && nrow(m) == nrow(R))
chk("Assoziation: Familien gleich", all(m$familie_r == m$familie_py))
chk("Assoziation: n gleich", all(m$n_r == m$n_py))
chk("Assoziation: NA-Muster ρ/P gleich", all(is.na(m$rho_r) == is.na(m$rho_py)) && all(is.na(m$p_r) == is.na(m$p_py)))
d <- function(x, y) max(abs(x - y), na.rm = TRUE)
chk(sprintf("Assoziation: max |Δρ| %.1e, |ΔP| %.1e, |Δq| %.1e", d(m$rho_r, m$rho_py), d(m$p_r, m$p_py), d(m$q_bh_r, m$q_bh_py)),
    d(m$rho_r, m$rho_py) < 1e-9 && d(m$p_r, m$p_py) < 1e-9 && d(m$q_bh_r, m$q_bh_py) < 1e-9)
chk(sprintf("association: q < 0.05 R %d = Python %d", sum(m$q_bh_r < 0.05, na.rm = TRUE), sum(m$q_bh_py < 0.05, na.rm = TRUE)),
    sum(m$q_bh_r < 0.05, na.rm = TRUE) == sum(m$q_bh_py < 0.05, na.rm = TRUE))

# ---- table A and age vs Spigelman
KP <- list("NK/T" = fread(file.path(fap_stage("nkt_spigelman"), "SP_01_klinik_je_spender.csv")),
           "MAC" = fread(file.path(fap_stage("mac_spigelman"), "MSP_01_klinik_je_spender.csv")))
PAT <- list("NK/T" = sort(unique(NF$sp)), "MAC" = sort(unique(MW$sp)))
for (pn in names(KP)) { k <- KP[[pn]]; k[, sp := z4(spender)]; setkey(k, sp); s <- PAT[[pn]]; g <- k[J(s)]$P2_stadium_III_IV; al <- AL[J(s)]$alter
  fm <- function(v) sprintf("%.1f (%.0f–%.0f)", median(v), min(v), max(v))
  ta <- S$ta[panel == pn]
  chk(sprintf("table A %s: median (range) 0–II / III–IV / total equal", pn),
      fm(al[g %in% 0]) == ta[["Stadium 0–II"]] && fm(al[g %in% 1]) == ta[["Stadium III–IV"]] && fm(al) == ta[["Gesamt"]])
  pw <- wilcox.test(al[g %in% 0], al[g %in% 1], exact = FALSE, correct = TRUE)$p.value
  chk(sprintf("table A %s: P Mann-Whitney |Δ| %.1e", pn, abs(pw - ta$p)), abs(pw - ta$p) < 1e-9)
  s2 <- s[s %in% k$sp]; r1 <- sp_rho(k[J(s2)]$P1_summe, AL[J(s2)]$alter)
  ks <- S$ks[panel == pn]
  chk(sprintf("%s: age ↔ Spigelman sum ρ/P equal", pn), abs(r1[["rho"]] - ks$effekt[1]) < 1e-9 && abs(r1[["p"]] - ks$p[1]) < 1e-9)
  st <- k[J(s2)]$P2_stadium_III_IV; a2 <- AL[J(s2)]$alter
  chk(sprintf("%s: age by stage (Mann-Whitney) P equal", pn), abs(wilcox.test(a2[st == 1], a2[st == 0], exact = FALSE, correct = TRUE)$p.value - ks$p[2]) < 1e-9) }

# ---- Altersadjustierung (partielle Spearman-Korrelation = Rang-Regression)
KW <- S$konf_werte; KO <- S$konf
KR <- KW[, { ry <- rank(y); rx <- rank(x); rz <- rank(alter)
  p0 <- if (parameter %in% c("P2_stadium_III_IV", "P7_papillenadenom")) wilcox.test(y[x == 1], y[x == 0], exact = FALSE, correct = TRUE)$p.value else sp_rho(x, y)[["p"]]
  pr <- cor(resid(lm(ry ~ rz)), resid(lm(rx ~ rz)))
  pl <- summary(lm(ry ~ rx + rz))$coefficients["rx", 4]
  list(n = .N, p0 = p0, rho_u = cor(rx, ry), rho_partiell = pr, p_adj = pl) }, by = .(panel, kennwert, gewebe, parameter)]
mk <- merge(KR, KO, by = c("panel", "kennwert", "gewebe", "parameter"), suffixes = c("_r", "_py"))
chk(sprintf("age adjustment: associations R %d = Python %d = shared %d", nrow(KR), nrow(KO), nrow(mk)), nrow(mk) == nrow(KO) && nrow(KR) == nrow(KO))
chk(sprintf("Altersadjustierung: unadjustiertes P = Originaltabelle, max |Δ| %.1e", d(mk$p0, mk$p_original)), d(mk$p0, mk$p_original) < 1e-9)
chk(sprintf("Altersadjustierung: ρ unadj. |Δ| %.1e, ρ partiell |Δ| %.1e, P_adj |Δ| %.1e", d(mk$rho_u, mk$rho_unadjustiert), d(mk$rho_partiell_r, mk$rho_partiell_py), d(mk$p_adj_r, mk$p_adj_py)),
    d(mk$rho_u, mk$rho_unadjustiert) < 1e-9 && d(mk$rho_partiell_r, mk$rho_partiell_py) < 1e-9 && d(mk$p_adj_r, mk$p_adj_py) < 1e-9)
cat(if (ok_all) "ALL CHECKS PASSED\n" else "CHECK FAILED\n")
quit(status = if (ok_all) 0 else 1)
