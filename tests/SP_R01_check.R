# SP_R01 - independent check of SP_01: clinical table with readxl (values) and tidyxl (yellow fill),
# Inputs from SP_00 (stage nkt_spigelman_input).
# endpoints with data.table, Spearman (cor.test, asymptotic) and Mann-Whitney (wilcox.test, asymptotic with correction),
# BH per area x tissue x parameter, main family, sensitivity S3; compared with Python (n, effect, p, q).
suppressMessages({library(data.table); library(readxl); library(tidyxl)})
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R")); H <- fap_stage("nkt_spigelman")
setwd(fap_stage("nkt_spigelman"))
A <- fap_stage("nkt_spigelman_input")
KL <- fap_ref("CLINICAL_XLSX")

# clinical data
K <- as.data.table(read_excel(KL, sheet = "Spigelman", skip = 1, col_types = "text", .name_repair = "minimal"))
K <- K[!is.na(ID)]
K[, ID := formatC(as.integer(ID), width = 4, flag = "0")]
stopifnot(all(grepl("^[0-9]{4}$", K$ID)), !anyDuplicated(K$ID))
num <- function(x) suppressWarnings(as.numeric(x))
KP <- data.table(spender = K$ID,
                 P1_summe = num(K[["Summe (ohne Papille)"]]),
                 P2_stadium_III_IV = as.integer(K[["Stadium (ohne Papille)"]] %in% c("III", "IV")),
                 P3_summe_papille = num(K[["Summe inkl. Papille"]]),
                 P4_max_score = num(K[["Max.-Score (berechnet o. Brief)"]]),
                 P5_anzahl_polypen = num(K[["Anzahl Duodenalpolypen"]]),
                 P6_groesse_mm = num(K[["Größe max. (mm)"]]),
                 P7_papillenadenom = as.integer(!is.na(K[["Papille: Größe (mm)"]]) | !is.na(K[["Papille: Pkt. Histologie"]]) | !is.na(K[["Papille: Pkt. Dysplasie"]])))
# yellow cells (imputed values) via tidyxl
zellen <- as.data.table(xlsx_cells(KL, sheets = "Spigelman"))
fmt <- xlsx_formats(KL)
farbe <- fmt$local$fill$patternFill$fgColor$rgb
zellen[, fill := farbe[local_format_id]]
idz <- zellen[col == 1 & row >= 3, .(row, id = character)]
gelb_rows <- unique(zellen[row >= 3 & fill %in% "FFFFFF00", row])
gelb <- formatC(as.integer(idz[row %in% gelb_rows, id]), width = 4, flag = "0")
cat("records with imputed values (R):", length(gelb), "\n")
PAR <- c(P1_summe = "spearman", P2_stadium_III_IV = "mw", P3_summe_papille = "spearman", P4_max_score = "spearman",
         P5_anzahl_polypen = "spearman", P6_groesse_mm = "spearman", P7_papillenadenom = "mw")

# samples and endpoints
P <- fread(file.path(A, "AN_02_proben.csv"), colClasses = list(character = "spender"))
P[, spender := formatC(as.integer(spender), width = 4, flag = "0")]
P[, gewebe := fifelse(ad == "Ad0", "normal", "Adenom")]
lang <- function(D, bereich) { D <- melt(D, id.vars = "probe", variable.factor = FALSE, value.name = "v"); D[, bereich := bereich]; D }
B <- list(lang(fread(file.path(A, "AN_05_populationen_je_probe.csv"))[, !c("n", "n_T", "n_N")], "Populationen (FINAL_K)"),
          lang(fread(file.path(A, "AN_14_abundanz_je_probe.csv")), "Sublinien-Abundanz (% Lin−)"),
          lang(fread(file.path(A, "AN_11_ilc_je_probe.csv"))[fassung == "FINAL_K", !c("fassung", "n_lin", "n_ilc")], "ILC (FINAL_K, streng CD3−)"),
          lang(fread(file.path(A, "AN_04_anteile_je_probe.csv"))[, c("probe", fread(file.path(A, "AN_04_ad0_ad1_cluster.csv"))$cluster), with = FALSE], "Metacluster"),
          lang(fread(file.path(A, "AN_24_je_probe.csv"))[, .(probe, ie_pct_trm, ie_pct_T, trm_pct_T)], "IE-TRM"))
E <- fread(file.path(A, "AN_15_kennwerte_je_probe.csv"))
E <- melt(E[, !"n"], id.vars = c("probe", "sublinie"), variable.factor = FALSE, value.name = "v")
E[, variable := paste(sublinie, variable, sep = " | ")]
E[, bereich := "Expression je Sublinie"]
D <- rbind(rbindlist(B), E[, .(probe, variable, v, bereich)])[probe %in% P$probe]
D <- merge(D, P[, .(probe, spender, gewebe)], by = "probe")
D <- D[is.finite(v)]

teste <- function(y, x, art) {
  ok <- is.finite(y) & is.finite(x); y <- y[ok]; x <- x[ok]
  if (art == "spearman") {
    if (length(y) < 10 || diff(range(y)) == 0) return(NULL)
    ct <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
    return(list(n = length(y), effekt = unname(ct$estimate), p = ct$p.value))
  }
  a <- y[x == 0]; b <- y[x == 1]
  if (length(a) < 5 || length(b) < 5) return(NULL)
  list(n = length(y), effekt = median(b) - median(a), p = suppressWarnings(wilcox.test(b, a, exact = FALSE, correct = TRUE)$p.value))
}
reihe <- function(k, gw) {
  if (gw == "Δ Adenom − normal") {
    w <- dcast(k, spender ~ gewebe, value.var = "v", fun.aggregate = mean)
    if (!all(c("normal", "Adenom") %in% names(w))) return(NULL)
    w <- w[is.finite(normal) & is.finite(Adenom)]
    return(w[, .(spender, v = Adenom - normal)])
  }
  k[gewebe == gw, .(v = mean(v)), by = spender]
}
erg <- list(); sens <- list()
for (k in split(D, by = c("bereich", "variable"))) {
  for (gw in c("normal", "Adenom", "Δ Adenom − normal")) {
    s <- reihe(k, gw)
    if (is.null(s)) next
    s <- merge(s, KP, by = "spender")
    for (pa in names(PAR)) {
      r <- teste(s$v, s[[pa]], PAR[[pa]])
      if (!is.null(r)) erg[[length(erg) + 1]] <- data.table(bereich = k$bereich[1], groesse = k$variable[1], gewebe = gw, parameter = pa, n_R = r$n, effekt_R = r$effekt, p_R = r$p)
    }
    for (vn in c("S0 Hauptanalyse", "S3 ohne Annahme-Zeilen")) {
      ss <- if (vn == "S0 Hauptanalyse") s else s[!spender %in% gelb]
      r <- teste(ss$v, ss$P1_summe, "spearman")
      if (!is.null(r)) sens[[length(sens) + 1]] <- data.table(bereich = k$bereich[1], groesse = k$variable[1], gewebe = gw, variante = vn, n_R = r$n, rho_R = r$effekt, p_R = r$p)
    }
  }
}
R <- rbindlist(erg)
R[, q_R := p.adjust(p_R, "BH"), by = .(bereich, gewebe, parameter)]
HAUPT <- data.table(bereich = c("Populationen (FINAL_K)", "Populationen (FINAL_K)", rep("ILC (FINAL_K, streng CD3−)", 3)),
                    groesse = c("T_CD8_TRM_CD69_CD103", "N_CD69_CD103", "ILC NKp44− CRTH2− (ILC1/ILC3 NKp44−)", "Anteil NKp44− CRTH2− an ILC", "ILC gesamt"))
R[, haupt := paste(bereich, groesse) %in% paste(HAUPT$bereich, HAUPT$groesse) & gewebe == "normal" & parameter == "P1_summe"]
R[haupt == TRUE, q_haupt_R := p.adjust(p_R, "BH")]
fwrite(R, file.path(H, "SP_R01_alle_tests_R.csv"))

Py <- fread(file.path(H, "SP_01_alle_tests.csv"))
M <- merge(R, Py, by = c("bereich", "groesse", "gewebe", "parameter"))
cat(sprintf("tests R %d, Python %d, shared %d\n", nrow(R), nrow(Py), nrow(M)))
cat(sprintf("n equal %d/%d; max |Δeffect| %.1e; max |Δp| %.1e; max |Δq| %.1e; p<0.05 equal %d; q<0.05 equal %d; q<0.10 equal %d\n",
            sum(M$n_R == M$n), nrow(M), max(abs(M$effekt_R - M$effekt)), max(abs(M$p_R - M$p)), max(abs(M$q_R - M$q_bh)),
            sum((M$p_R < .05) == (M$p < .05)), sum((M$q_R < .05) == (M$q_bh < .05)), sum((M$q_R < .10) == (M$q_bh < .10))))
MH <- M[haupt == TRUE]
cat(sprintf("Hauptfamilie: %d Endpunkte, max |Δq_haupt| %.1e\n", nrow(MH), max(abs(MH$q_haupt_R - MH$q_haupt))))
S <- rbindlist(sens)
SP <- fread(file.path(H, "SP_01_sensitivitaet_P1.csv"))
MS <- merge(S, SP, by = c("bereich", "groesse", "gewebe", "variante"))
cat(sprintf("sensitivity: R %d, Python %d, shared %d; n equal %d; max |Δrho| %.1e; max |Δp| %.1e\n",
            nrow(S), nrow(SP), nrow(MS), sum(MS$n_R == MS$n), max(abs(MS$rho_R - MS$rho)), max(abs(MS$p_R - MS$p))))
# descriptive: sex and run
SX <- fread(file.path(A, "AN_24_geschlecht_je_spender.csv"), colClasses = "character")
DK <- merge(KP[spender %in% P$spender], unique(P[, .(spender, run)])[, .SD[1], by = spender], by = "spender")
DK <- merge(DK, SX[, .(spender, sex)], by = "spender")
cat(sprintf("descriptive R: P1 w vs m p %.6f; Fisher stage×sex p %.6f; Kruskal P1 by run p %.6f\n",
            wilcox.test(DK[sex == "w", P1_summe], DK[sex == "m", P1_summe], exact = FALSE, correct = TRUE)$p.value,
            fisher.test(table(DK$sex, DK$P2_stadium_III_IV))$p.value, kruskal.test(P1_summe ~ factor(run), data = DK)$p.value))
fap_rows("tests", nrow(R), nrow(Py), nrow(M)); fap_same("n", M$n_R, M$n, 0); fap_same("effect", M$effekt_R, M$effekt); fap_same("p", M$p_R, M$p); fap_same("q", M$q_R, M$q_bh); fap_same("q main family", MH$q_haupt_R, MH$q_haupt)
fap_rows("sensitivity", nrow(S), nrow(SP), nrow(MS))
fap_same("sensitivity n", MS$n_R, MS$n, 0); fap_same("sensitivity rho", MS$rho_R, MS$rho); fap_same("sensitivity p", MS$p_R, MS$p)
fap_finish()
