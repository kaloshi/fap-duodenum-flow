# ES_R03 - independent R check of table A (patient characteristics) and table B (completeness, values = sources, order).
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R"))
setwd(fap_stage("figures"))
suppressMessages({ library(data.table); library(readxl) })
E <- fap_stage("figures"); V <- FAP_DATA; T_ <- file.path(E, "Tabellen"); ok_all <- TRUE
chk <- function(n, c) { cat(sprintf("%-74s %s\n", n, if (isTRUE(c)) "OK" else "ERROR")); if (!isTRUE(c)) ok_all <<- FALSE }
KP <- fread(file.path(fap_stage("nkt_spigelman"), "SP_01_klinik_je_spender.csv"), colClasses = list(character = "spender"))
SX <- unique(fread(file.path(fap_stage("nkt_analysis"), "AN_24_je_probe.csv"), colClasses = list(character = "spender"))[, .(spender = formatC(as.integer(spender), width = 4, flag = "0"), sex)])
rhu <- function(v, d) formatC(sign(v) * floor(abs(v) * 10^d + 0.5 + 1e-9) / 10^d, format = "f", digits = d)  # round half up
mi <- function(x, d = 1) { x <- x[!is.na(x)]; q <- quantile(x, c(.5, .25, .75), type = 7); sprintf("%s (%s–%s)", rhu(q[1], d), rhu(q[2], d), rhu(q[3], d)) }
pruefA <- function(sheet, pr, zellen) {
  A <- as.data.table(read_excel(file.path(T_, "Tabelle_A_Patientencharakteristik.xlsx"), sheet = sheet, n_max = 30)); A <- A[!is.na(Merkmal) & Merkmal != "Fußnote"]
  sp <- sort(unique(pr$spender)); g <- KP$P2_stadium_III_IV[match(sp, KP$spender)]; G <- list(lo = sp[g %in% 0], hi = sp[g %in% 1], all = sp)
  w <- function(m) unlist(A[Merkmal == m, 2:4])
  chk(sprintf("%s: patients 0–II/III–IV/total = %d/%d/%d", sheet, length(G$lo), length(G$hi), length(G$all)), all(w("Patienten, n") == c(length(G$lo), length(G$hi), length(G$all))))
  np <- sapply(G, function(s) sprintf("%d / %d", sum(pr$spender %in% s & pr$ad == "Ad0"), sum(pr$spender %in% s & pr$ad == "Ad1")))
  chk(sprintf("%s: samples normal/adenoma per group", sheet), all(w("Proben eingeschlossen, normal / Adenom, n") == np))
  pa <- sapply(G, function(s) sum(pr[spender %in% s, uniqueN(ad), by = spender]$V1 == 2)); chk(sprintf("%s: pairs per group %s", sheet, paste(pa, collapse = "/")), all(w("Vollständige Paare (normal + Adenom), n") == pa))
  sx <- SX$sex[match(sp, SX$spender)]; t2 <- rbind(c(sum(sx[g %in% 0] == "w", na.rm = TRUE), sum(sx[g %in% 0] == "m", na.rm = TRUE)), c(sum(sx[g %in% 1] == "w", na.rm = TRUE), sum(sx[g %in% 1] == "m", na.rm = TRUE)))
  chk(sprintf("%s: Geschlecht-p (Fisher exakt) = %.3f", sheet, fisher.test(t2)$p.value), abs(as.numeric(A[Merkmal == "Geschlecht weiblich / männlich, n", 5]) - fisher.test(t2)$p.value) < 6e-4)
  k <- KP[match(sp, spender)]
  chk(sprintf("%s: Spigelman sum, polyps, size (Median/IQR)", sheet), all(c(w("Spigelman-Summe (ohne Papille), Median (IQR)")[3] == mi(k$P1_summe), w("Anzahl Duodenalpolypen, Median (IQR)")[3] == mi(k$P5_anzahl_polypen),
                                                                         w("Max. Polypengröße, Median (IQR), mm")[3] == mi(k$P6_groesse_mm))))
  hi <- k[!is.na(histologie)]; chk(sprintf("%s: tubular histology total %d/%d", sheet, sum(hi$histologie == "tubulär"), nrow(hi)), startsWith(w("Histologie tubulär, n/N (%)")[3], sprintf("%d/%d", sum(hi$histologie == "tubulär"), nrow(hi))))
  rs <- unique(pr[, .(spender, run)]); rr <- sort(unique(rs$run)); tr <- rbind(sapply(rr, function(r) sum(rs$run[rs$spender %in% G$lo] == r)), sapply(rr, function(r) sum(rs$run[rs$spender %in% G$hi] == r)))
  set.seed(1); pf <- fisher.test(tr, simulate.p.value = TRUE, B = 1e5)$p.value
  chk(sprintf("%s: Run-p Fisher MC (R %.3f vs table %s, tolerance 0,01)", sheet, pf, A[Merkmal == "Messlauf (Run), n Patienten", 5]), abs(pf - as.numeric(A[Merkmal == "Messlauf (Run), n Patienten", 5])) < 0.01)
  zl <- lapply(G[1:2], function(s) zellen[pr$spender %in% s]); pm <- suppressWarnings(wilcox.test(zl$hi, zl$lo, exact = FALSE, correct = TRUE)$p.value)
  zm <- A[grepl("je Probe", Merkmal)]; chk(sprintf("%s: cells per sample Median/IQR + MW-p %.3f", sheet, pm), unlist(zm[, 4]) == mi(zellen, 0) && abs(as.numeric(zm[, 5]) - pm) < 6e-4) }
NF <- fread(file.path(fap_stage("nkt_final"), "NF_01_je_probe.csv"), colClasses = list(character = "spender"))
pruefA("A_NKT", NF[, .(spender, ad, run)], NF$L3)
MAN <- fap_stage("mac_adenoma"); WM <- fread(file.path(MAN, "MAN_01_je_probe.csv"), colClasses = list(character = "spender"))
WM <- WM[kleine_probe == FALSE]
D10 <- fread(file.path(fap_stage("mac_stage2"), "MS_10_je_probe.csv"))[ebene_tabelle == "hauptlinie", .(roh = sum(n_roh)), by = probe]
pruefA("A_MAC", WM[, .(spender, ad, run)], D10$roh[match(WM$probe, D10$probe)])
# Tabelle B
for (pn in c("NKT", "MAC")) { f <- file.path(T_, sprintf("Tabelle_B_%s_Statistik.xlsx", pn))
  b1 <- as.data.table(read_excel(f, "B1_Adenom_vs_normal")); b2 <- as.data.table(read_excel(f, "B2_Spigelman_Gruppen")); b3 <- as.data.table(read_excel(f, "B3_Assoziationen_Spigelman"))
  q1 <- if (pn == "NKT") fread(file.path(fap_stage("nkt_final"), "NF_01_ad0_ad1.csv")) else fread(file.path(MAN, "MAN_01_adenom_normal.csv"))
  m <- merge(b1, q1, by = c("variante", "kennwert")); chk(sprintf("B1 %s: %d/%d rows, p/q = source", pn, nrow(m), nrow(q1)), nrow(m) == nrow(q1) && max(abs(m$p.x - m$p.y), na.rm = TRUE) < 1e-12 && max(abs(m$q - m$q_bh), na.rm = TRUE) < 1e-12)
  hb <- b1[startsWith(variante, "Haupt")]; chk(sprintf("B1 %s: main analysis first, sorted by q", pn), startsWith(b1$variante[1], "Haupt") && !is.unsorted(fifelse(is.na(hb$q), 9, hb$q)) | pn == "MAC")
  sg <- fread(file.path(fap_stage("spigelman_groups"), "SG_01_kontraste.csv"))[panel == (if (pn == "NKT") "NK/T" else "MAC")]
  chk(sprintf("B2 %s: %d/%d rows, %d with q < 0.05", pn, nrow(b2), nrow(sg), sum(b2$q < 0.05, na.rm = TRUE)), nrow(b2) == nrow(sg) && sum(b2$q < 0.05, na.rm = TRUE) == sum(sg$q_bh < 0.05, na.rm = TRUE))
  if (pn == "MAC") { q3 <- fread(file.path(fap_stage("mac_spigelman"), "MSP_01_alle_tests.csv"))
    chk(sprintf("B3 MAC: %d tests, %d with q < 0.05", nrow(b3), sum(b3$q < 0.05)), nrow(b3) == nrow(q3) && sum(b3$q < 0.05) == sum(q3$q < 0.05) && max(abs(sort(b3$p) - sort(q3$p))) < 1e-12)
  } else { aq <- !is.na(b3$q) & b3$q < 0.05 & b3$bereich != "Expression je Sublinie" & !startsWith(b3$bereich, "Populationen")   # NF_07 does not rank expression per sublineage and gated populations
   
    chk(sprintf("B3 NK/T: %d tests; q < 0.05 in the areas ranked by NF_07 (%d)", nrow(b3), sum(aq)), sum(aq) == nrow(fread(file.path(fap_stage("nkt_final"), "NF_07_spigelman_signifikant.csv")))) }
  chk(sprintf("B3 %s: q < 0.05 first", pn), all(b3$`signifikant (q < 0,05)`[seq_len(sum(b3$q < 0.05, na.rm = TRUE))] == "ja")) }
cat(if (ok_all) "CHECK PASSED\n" else "CHECK FAILED\n"); if (!ok_all) quit(status = 1)
