# NF_R07 - R check of the workbook of NF_07: (1) paired sheets = NF_01 values in the order of pairs, (2) Spigelman associations recalculated from the XY sheets
# (n, p, without follicle-suspect samples, without stage 0), (3) ranking = main analysis of NF_01.
suppressMessages({ library(data.table); library(readxl) })
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R")); H <- fap_stage("nkt_final"); V <- FAP_DATA
setwd(fap_stage("nkt_final"))
X <- file.path(H, "Ergebnisse_NF07", "NKT_Prism_Werte.xlsx"); ok_all <- TRUE
eq <- function(a, b) (is.na(a) && is.na(b)) || isTRUE(abs(a - b) < 1e-9)   # missing values must agree
chk <- function(name, cond) { cat(sprintf("%-70s %s\n", name, if (isTRUE(cond)) "OK" else "ERROR")); if (!isTRUE(cond)) ok_all <<- FALSE }
W <- fap_rename_cols(fread(file.path(H, "NF_01_je_probe.csv"))); setkey(W, probe)
PA <- fread(file.path(fap_stage("nkt_spigelman_input"), "AN_04_paare.csv"))
R1 <- fread(file.path(H, "NF_01_ad0_ad1.csv"))[variante %like% "^Haupt"]; R1[, kennwert := fap_rename_keys(kennwert)]
mx <- 0; nk <- 0
for (sh in grep("^AdN_", excel_sheets(X), value = TRUE)) { d <- as.data.table(read_excel(X, sh))
  for (cc in grep(" \\| Normal$", names(d), value = TRUE)) { k <- sub(" \\| Normal$", "", cc); nk <- nk + 1
    mx <- max(mx, abs(d[[cc]] - W[PA$ad0][[k]]), abs(d[[paste0(k, " | Adenom")]] - W[PA$ad1][[k]]), na.rm = TRUE) } }
chk(sprintf("AdN sheets: %d readouts, values = NF_01 (max |Δ| %.1e)", nk, mx), nk == nrow(R1) && mx < 1e-12)
RA <- as.data.table(read_excel(X, "01_Rangliste_AdN")); m <- merge(RA, R1, by = "kennwert")
chk("ranking AdN: p/q = NF_01, sorted by q", nrow(m) == nrow(R1) && max(abs(m$p.x - m$p.y)) < 1e-12 && !is.unsorted(RA$q_bh))
PN <- c(P1_summe = "Spigelman sum", P2_stadium_III_IV = "Stage III–IV (0/1)", P3_summe_papille = "Sum incl. papilla", P4_max_score = "Max. score",
        P5_anzahl_polypen = "Duodenal polyps, n", P6_groesse_mm = "Max. polyp size (mm)", P7_papillenadenom = "Papillary adenoma (0/1)")
ST <- as.data.table(read_excel(X, "02_Rangliste_Spigelman")); SH <- c(normal = "Spig_normal", Adenom = "Spig_Adenom", "Δ Adenom − normal" = "Spig_Delta")
tst <- function(y, x, art) { ok <- is.finite(y) & is.finite(x); y <- y[ok]; x <- x[ok]
  if (art == "spearman") return(c(length(y), if (length(y) >= 10) suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE)$p.value) else NA))
  if (min(sum(x == 1), sum(x == 0)) < 5) return(c(length(y), NA))   # minimum group size as in NF_07
  c(length(y), suppressWarnings(wilcox.test(y[x == 1], y[x == 0], exact = FALSE, correct = TRUE)$p.value)) }
for (i in seq_len(nrow(ST))) { r <- ST[i]; d <- as.data.table(read_excel(X, SH[[r$gewebe]])); y <- as.numeric(d[[r$kennwert]]); x <- as.numeric(d[[PN[[r$parameter]]]])
  a <- tst(y, x, r$test); f <- d$Follikel_Verdacht == "nein"; b <- tst(y[f], x[f], r$test); s0 <- d[["Spigelman sum"]] > 0; s <- tst(y[s0], x[s0], r$test)
  chk(sprintf("association %2d (%s, %s): n %d, p %.4f", r$rang, substr(r$kennwert, 1, 28), r$gewebe, a[1], a[2]),
      a[1] == r$n && eq(a[2], r$p) && eq(b[2], as.numeric(r$p_ohne_Follikel)) && b[1] == r$n_ohne_Follikel && eq(s[2], as.numeric(r$p_ohne_Spigelman0))) }
chk("ranking Spigelman sorted by q", !is.unsorted(ST$q))
cat(if (ok_all) "CHECK PASSED\n" else "CHECK FAILED\n"); if (!ok_all) quit(status = 1)
