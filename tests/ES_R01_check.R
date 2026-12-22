# ES_R01 - R check of the workbooks of ES_01: paired and group sheets against NF_01/MAN_01, K1/K2 per group recalculated from the group sheets (= SG_01).
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R"))
setwd(fap_stage("figures"))
suppressMessages({ library(data.table); library(readxl) })
E <- fap_stage("figures"); V <- FAP_DATA; ok_all <- TRUE
chk <- function(n, c) { cat(sprintf("%-72s %s\n", n, if (isTRUE(c)) "OK" else "ERROR")); if (!isTRUE(c)) ok_all <<- FALSE }
wx <- function(b, a) { d <- b - a; dz <- d[d != 0]; if (!length(dz)) return(1); ex <- length(dz) < 50 && !any(duplicated(rank(abs(dz)))) && length(dz) == length(d)
  suppressWarnings(wilcox.test(b, a, paired = TRUE, exact = ex, correct = TRUE)$p.value) }
SG <- fread(file.path(fap_stage("spigelman_groups"), "SG_01_kontraste.csv"))[variante == "Hauptanalyse"]; SG[, kennwert := fap_rename_keys(kennwert)]
pruef <- function(pn, X, W, ad0, ad1) { panel <- pn
  mx <- 0; nk <- 0
  for (sh in grep("^AdN_", excel_sheets(X), value = TRUE)) { d <- as.data.table(read_excel(X, sh))
    for (cc in grep(" \\| Ad0$", names(d), value = TRUE)) { k <- sub(" \\| Ad0$", "", cc); nk <- nk + 1
      mx <- max(mx, abs(d[[cc]] - W[ad0][[k]]), abs(d[[paste0(k, " | Ad1")]] - W[ad1][[k]]), na.rm = TRUE) } }
  chk(sprintf("%s AdN sheets: %d readouts = source (max |Δ| %.1e)", panel, nk, mx), mx < 1e-12 && nk > 0)
  ng <- 0; dmax <- 0
  for (sh in grep("^Gruppen_", excel_sheets(X), value = TRUE)) { d <- as.data.table(read_excel(X, sh))
    for (cc in grep(" \\| 0–II Ad0$", names(d), value = TRUE)) { k <- sub(" \\| 0–II Ad0$", "", cc)
      for (gl in c("0–II", "III–IV")) { a <- as.numeric(d[[paste0(k, " | ", gl, " Ad0")]]); b <- as.numeric(d[[paste0(k, " | ", gl, " Ad1")]]); m <- is.finite(a) & is.finite(b)
        p <- if (sum(m) >= 5) wx(b[m], a[m]) else NA_real_; ref <- SG[SG$panel == pn & SG$kennwert == k & startsWith(SG$kontrast, if (gl == "0–II") "K1" else "K2")]
        if (nrow(ref) == 1) { ng <- ng + 1; if (!(is.na(p) && is.na(ref$p))) dmax <- max(dmax, abs(p - ref$p)); if (sum(m) != ref$n1) dmax <- Inf } } } }
  chk(sprintf("%s group sheets: %d K1/K2-tests from sheet = SG_01 (max |Δp| %.1e)", panel, ng, dmax), ng > 0 && dmax < 1e-9) }
NKF <- fap_stage("nkt_final"); W <- fap_rename_cols(fread(file.path(NKF, "NF_01_je_probe.csv"))); setkey(W, probe)
PA <- fread(file.path(fap_stage("nkt_spigelman_input"), "AN_04_paare.csv"))
pruef("NK/T", file.path(E, "NKT", "NKT_Prism_Werte.xlsx"), W, PA$ad0, PA$ad1)
MAN <- fap_stage("mac_adenoma"); WM <- fread(file.path(MAN, "MAN_01_je_probe.csv"), colClasses = list(character = "spender")); setkey(WM, probe)
KPM <- fread(file.path(fap_stage("mac_spigelman"), "MSP_01_klinik_je_spender.csv"), colClasses = list(character = "spender"))
PM <- fread(file.path(MAN, "MAN_01_paare.csv"), colClasses = list(character = "spender"))
pruef("MAC", file.path(E, "MAC", "MAC_Prism_Werte.xlsx"), WM, PM$ad0, PM$ad1)
cat(if (ok_all) "CHECK PASSED\n" else "CHECK FAILED\n"); if (!ok_all) quit(status = 1)
