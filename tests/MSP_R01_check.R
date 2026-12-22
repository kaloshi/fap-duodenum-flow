# MSP_R01 - independent R check of MSP_01: own sample -> donor assignment from the file names,
# clinical table with readxl/tidyxl, endpoints from MS_10_je_probe.csv/MS_11_je_probe.csv, own tests (cor.test asymptotic, wilcox.test with correction), BH,
# sensitivity S3/S4/PC+; compared with Python (n, effect, p, q).
suppressMessages({library(data.table); library(readxl); library(tidyxl)})
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R")); H <- fap_stage("mac_spigelman")
setwd(fap_stage("mac_spigelman"))
VI <- FAP_DATA; S2 <- fap_stage("mac_stage2")
KL <- fap_ref("CLINICAL_XLSX")

# assignment from file names
f <- unlist(lapply(fap_runs("mac"), function(r) { x <- list.files(file.path(VI, paste0("MAC_Run_", r)), pattern = "^D.* Raw\\.fcs$"); setNames(x, rep(r, length(x))) }))
PR <- data.table(run = as.integer(names(f)), datei = f)
PR[, `:=`(well = sub(" .*", "", datei), spender = sub(".*ID([0-9]{4}).*", "\\1", datei), ad = sub(".*_(Ad[01])_.*", "\\1", datei))]
PR[, spender := fap_donor(spender)]
PR[, probe := paste0("R", run, "_", well)]; PR[, gewebe := fifelse(ad == "Ad0", "normal", "Adenom")]
PR <- PR[!(spender %in% fap_excluded_donors())]
D <- fread(file.path(S2, "MS_10_je_probe.csv"), na.strings = "")
D[is.na(subset), subset := ""]
kl <- unique(D[, .(probe, kleine_probe)])
PR <- merge(PR, kl, by = "probe", all.x = TRUE)
E <- PR[!is.na(kleine_probe) & kleine_probe == FALSE]
cat(sprintf("R: samples included %d (adenoma %d, normal %d)\n", nrow(E), sum(E$gewebe == "Adenom"), sum(E$gewebe == "normal")))
Ppy <- fread(file.path(H, "MSP_01_proben.csv"), colClasses = list(character = "spender"))
stopifnot(setequal(Ppy[einschluss == TRUE, probe], E$probe), all(merge(Ppy, PR, by = "probe")[, spender.x == spender.y & ad.x == ad.y]))
cat("sample list and assignment = Python\n")

# clinical data
K <- as.data.table(read_excel(KL, sheet = "Spigelman", skip = 1, col_types = "text", .name_repair = "minimal")); K <- K[!is.na(ID)]
K[, ID := formatC(as.integer(ID), width = 4, flag = "0")]
num <- function(x) suppressWarnings(as.numeric(x))
KP <- data.table(spender = K$ID, P1_summe = num(K[["Summe (ohne Papille)"]]), P2_stadium_III_IV = as.integer(K[["Stadium (ohne Papille)"]] %in% c("III", "IV")),
                 P3_summe_papille = num(K[["Summe inkl. Papille"]]), P4_max_score = num(K[["Max.-Score (berechnet o. Brief)"]]),
                 P5_anzahl_polypen = num(K[["Anzahl Duodenalpolypen"]]), P6_groesse_mm = num(K[["Größe max. (mm)"]]),
                 P7_papillenadenom = as.integer(!is.na(K[["Papille: Größe (mm)"]]) | !is.na(K[["Papille: Pkt. Histologie"]]) | !is.na(K[["Papille: Pkt. Dysplasie"]])))
z <- as.data.table(xlsx_cells(KL, sheets = "Spigelman")); fm <- xlsx_formats(KL); z[, fill := fm$local$fill$patternFill$fgColor$rgb[local_format_id]]
idz <- z[col == 1 & row >= 3, .(row, id = character)]
gelb <- formatC(as.integer(idz[row %in% unique(z[row >= 3 & fill %in% "FFFFFF00", row]), id]), width = 4, flag = "0")
PAR <- c(P1_summe = "spearman", P2_stadium_III_IV = "mw", P3_summe_papille = "spearman", P4_max_score = "spearman", P5_anzahl_polypen = "spearman", P6_groesse_mm = "spearman", P7_papillenadenom = "mw")

# Endpunkte
hl <- D[ebene_tabelle == "hauptlinie"]
kn <- hl[, .(nk = sum(n_roh)), by = .(probe, komp)]
mn <- hl[hauptlinie == "Macrophages", .(probe, nm = n_roh)]
ZU <- fread(file.path(S2, "MS_10_zuordnung_feincluster.csv")); eb <- unique(ZU[, .(subset, ebene)])[!duplicated(subset)]
EP <- list()
HT <- c("B cells", "Plasma cells", "Macrophages", "Dendritic cells", "CD11b+CD24+ HLA-DR-lo, SSC hoch (Eos-Verdacht)", "Granulocytes", "NK/T")
for (h in HT) EP[[length(EP) + 1]] <- hl[hauptlinie == h, .(bereich = "H", metrik = "L", endpunkt = h, probe, wert = pct_leukozyten)]
su <- merge(D[ebene_tabelle == "subset"], eb, by = "subset"); su <- merge(su, kn, by = c("probe", "komp")); su <- merge(su, mn, by = "probe", all.x = TRUE)
su[, bereich := fifelse(startsWith(ebene, "robust"), "S", "S*")]; su[, endpunkt := paste(hauptlinie, "|", subset)]
EP[[length(EP) + 1]] <- su[, .(bereich, metrik = "L", endpunkt, probe, wert = pct_leukozyten)]
EP[[length(EP) + 1]] <- su[, .(bereich, metrik = "K", endpunkt, probe, wert = fifelse(nk >= 20, pct_kompartiment, NA_real_))]
EP[[length(EP) + 1]] <- su[hauptlinie == "Macrophages", .(bereich, metrik = "M", endpunkt, probe, wert = fifelse(nm >= 20, pct_makrophagen, NA_real_))]
v <- merge(hl[hauptlinie %in% c("Plasma cells", "Macrophages")], kn, by = c("probe", "komp"))
EP[[length(EP) + 1]] <- v[, .(bereich = "V", metrik = "K", endpunkt = paste0(hauptlinie, " / Kompartiment ", komp), probe, wert = fifelse(nk >= 20, pct_kompartiment, NA_real_))]
EP <- rbindlist(EP)
M11 <- fread(file.path(S2, "MS_11_je_probe.csv")); M11[, wert := 100 * (pc_final_MS10 + pc_cd45neg_verdacht) / leukozyten_MS10]

spw <- function(d, gew) {
  d <- merge(d, E[, .(probe, spender, gewebe)], by = "probe")
  if (gew == "Δ Adenom − normal") { w <- dcast(d, spender ~ gewebe, value.var = "wert"); w <- w[!is.na(Adenom) & !is.na(normal)]; return(w[, .(spender, wert = Adenom - normal)]) }
  d[gewebe == gew & !is.na(wert), .(spender, wert)]
}
tst <- function(y, x, art) {
  ok <- is.finite(y) & is.finite(x); y <- y[ok]; x <- x[ok]
  if (art == "spearman") { if (length(y) < 10 || diff(range(y)) == 0 || diff(range(x)) == 0) return(NULL)
    ct <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE)); return(list(n = length(y), effekt = unname(ct$estimate), p = ct$p.value)) }
  a <- y[x == 0]; b <- y[x == 1]; if (length(a) < 5 || length(b) < 5) return(NULL)
  list(n = length(y), effekt = median(b) - median(a), p = suppressWarnings(wilcox.test(b, a, exact = FALSE, correct = TRUE))$p.value)
}
G <- c("Adenom", "normal", "Δ Adenom − normal"); R <- list(); S <- list()
for (k in unique(EP[, paste(bereich, metrik, endpunkt, sep = "\r")])) {
  p3 <- strsplit(k, "\r")[[1]]; d <- EP[bereich == p3[1] & metrik == p3[2] & endpunkt == p3[3]]
  for (g in G) {
    w <- merge(spw(d, g), KP, by = "spender")
    for (pa in names(PAR)) {
      t <- tst(w$wert, w[[pa]], PAR[[pa]]); if (!is.null(t)) R[[length(R) + 1]] <- data.table(bereich = p3[1], metrik = p3[2], endpunkt = p3[3], gewebe = g, parameter = pa, n = t$n, effekt = t$effekt, p = t$p)
      if (pa %in% c("P1_summe", "P5_anzahl_polypen")) {
        for (sv in c("S3 ohne Annahme (gelb)", "S4 ohne Spigelman 0")) {
          ww <- if (sv == "S3 ohne Annahme (gelb)") w[!spender %in% gelb] else w[P1_summe > 0]
          t2 <- tst(ww$wert, ww[[pa]], PAR[[pa]]); if (!is.null(t2)) S[[length(S) + 1]] <- data.table(bereich = p3[1], metrik = p3[2], endpunkt = p3[3], gewebe = g, parameter = pa, sensitivitaet = sv, n = t2$n, effekt = t2$effekt, p = t2$p)
        }
        if (p3[1] == "H" && p3[3] == "Plasma cells") {
          w3 <- merge(spw(M11[, .(probe, wert)], g), KP, by = "spender"); t3 <- tst(w3$wert, w3[[pa]], PAR[[pa]])
          if (!is.null(t3)) S[[length(S) + 1]] <- data.table(bereich = "H", metrik = "L", endpunkt = "Plasma cells", gewebe = g, parameter = pa, sensitivitaet = "PC inkl. CD45-neg. Verdacht (MS_11)", n = t3$n, effekt = t3$effekt, p = t3$p)
        }
      }
    }
  }
}
R <- rbindlist(R); S <- rbindlist(S)
R[, q := p.adjust(p, "BH"), by = .(bereich, metrik, gewebe, parameter)]
Py <- fread(file.path(H, "MSP_01_alle_tests.csv")); Ps <- fread(file.path(H, "MSP_01_sensitivitaet.csv"))
key <- c("bereich", "metrik", "endpunkt", "gewebe", "parameter")
M <- merge(R, Py, by = key, all = TRUE, suffixes = c("_R", "_py"))
cat(sprintf("tests R %d, Python %d, shared %d\n", nrow(R), nrow(Py), sum(!is.na(M$p_R) & !is.na(M$p_py))))
cat(sprintf("max |Δ| n %g, Effekt %.2e, p %.2e, q %.2e\n", max(abs(M$n_R - M$n_py)), max(abs(M$effekt_R - M$effekt_py)), max(abs(M$p_R - M$p_py)), max(abs(M$q_R - M$q_py))))
MS <- merge(S, Ps, by = c(key, "sensitivitaet"), all = TRUE, suffixes = c("_R", "_py"))
cat(sprintf("sensitivity R %d, Python %d; max |Δ| n %g, effect %.2e, p %.2e\n", nrow(S), nrow(Ps), max(abs(MS$n_R - MS$n_py)), max(abs(MS$effekt_R - MS$effekt_py)), max(abs(MS$p_R - MS$p_py))))
stopifnot(max(abs(M$n_R - M$n_py)) == 0, max(abs(M$effekt_R - M$effekt_py)) < 1e-9, max(abs(MS$effekt_R - MS$effekt_py)) < 1e-9, max(abs(MS$p_R - MS$p_py)) < 1e-9)
stopifnot(nrow(R) == nrow(Py), nrow(S) == nrow(Ps), !anyNA(M$p_R), !anyNA(M$p_py), max(abs(M$p_R - M$p_py)) < 1e-9, max(abs(M$q_R - M$q_py)) < 1e-9)
fwrite(R, file.path(H, "MSP_R01_alle_tests_R.csv"))
cat("CHECK PASSED\n")
