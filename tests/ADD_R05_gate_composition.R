# ADD_R05 - independent R check of ADD_05: composition of the F1 gates by cluster sublineage from the FCS files (flowCore), gates as in AN_05. Tolerance 1e-9.
suppressMessages({ library(data.table); library(flowCore) })
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R"))
V <- FAP_DATA; A <- fap_stage("nkt_analysis"); OUT <- file.path(fap_stage("additional"), "gate_composition")
erg <- c(); fehler <- 0
pr <- function(txt, ok) { erg <<- c(erg, paste(if (isTRUE(ok)) "OK    " else "FEHLER", txt)); if (!isTRUE(ok)) fehler <<- fehler + 1 }
MK <- rownames(read.csv(file.path(fap_ref("NKT_SPECTRA_DIR"), "G2P2.csv"), row.names = 1, check.names = FALSE))
CYt <- fread(fap_ref("NKT_THRESHOLDS")); CY <- setNames(CYt$schwelle, CYt$marker)
P <- fread(file.path(A, "AN_02_proben.csv"), colClasses = list(character = "spender")); P <- P[!(fap_pad(spender) %in% fap_excluded_donors())]; Z <- fread(file.path(A, "AN_08_zellen_sublinie.csv.gz")); A05 <- fread(file.path(A, "AN_05_populationen_je_probe.csv"))
G <- list(T_CD8_TRM_CD69_CD103 = list("T", function(p) p("CD8a") & !p("CD4") & p("CD69") & p("CD103"), "CD8 TRM (gated)"),
          T_CD8 = list("T", function(p) p("CD8a") & !p("CD4"), "CD8 (gated)"), T_CD4 = list("T", function(p) p("CD4") & !p("CD8a"), "CD4 (gated)"),
          T_CD8_CD94 = list("T", function(p) p("CD8a") & p("CD94"), "CD8 CD94+ (gated)"), T_gd = list("T", function(p) p("TCRgd"), "γδ T (gated)"),
          T_CD4_TRM_CD69_CD103 = list("T", function(p) p("CD4") & !p("CD8a") & p("CD69") & p("CD103"), "CD4 TRM (gated)"),
          N_NK_CD56_oder_CD94 = list("N", function(p) p("CD56") | p("CD94"), "CD3− CD56+ or CD94+ (gated)"),
          N_ILC3_ckit_NKp44 = list("N", function(p) p("c-kit") & p("NKp44"), "CD3− c-kit+ NKp44+ (gated)"), N_ILC2_CRTH2 = list("N", function(p) p("CRTH2"), "CD3− CRTH2+ (gated)"),
          T_CD56 = list("T", function(p) p("CD56"), "T CD56+ (state)"), N_CD69_CD103 = list("N", function(p) p("CD69") & p("CD103"), "CD3− CD69+CD103+ (state)"))
rows <- list(); je <- list(); ra <- c(0, 0)
for (i in seq_len(nrow(P))) {
  p <- P[i]; zz <- Z[probe == p$probe]
  f <- Sys.glob(file.path(V, sprintf("NK_Run_%d_entmischt", p$run), "FCS", "FINAL_K", paste0(p$well, " *.fcs")))[1]
  X <- asinh(exprs(read.FCS(f, transformation = FALSE, truncate_max_range = FALSE, emptyValue = FALSE))[zz$ev + 1, MK, drop = FALSE] / 6000)
  ps <- function(m) X[, m] > CY[[m]]
  for (g in names(G)) { b <- zz$ebene == G[[g]][[1]]; m <- b & G[[g]][[2]](ps)
    je[[length(je) + 1]] <- data.table(probe = p$probe, gate = g, pct = 100 * sum(m) / sum(b))
    if (sum(m)) rows[[length(rows) + 1]] <- data.table(probe = p$probe, gate = g, sublinie = zz$sublinie[m]) }
  r <- zz$sublinie == "CD8 CD45RA+RO-"; ra <- ra + c(sum(r), sum(r & ps("CD69") & ps("CD103")))
}
JE <- rbindlist(je); R <- rbindlist(rows)
mm <- merge(JE, melt(A05, id.vars = "probe", variable.name = "gate", value.name = "a05"), by = c("probe", "gate"))
pr(sprintf("gate fractions per sample = AN_05: %d values, max |Δ| %.2e", nrow(mm), max(abs(mm$pct - mm$a05))), nrow(mm) == 11 * nrow(P) &&
    max(abs(mm$pct - mm$a05)) < 1e-9)
K <- R[, .N, by = .(gate, sublinie)]; K[, pct := 100 * N / sum(N), by = gate]
SUB <- c("CD8 Trm", "CD8 CD45RA+RO-", "CD8 CD69-", "CD8 CD69+ CD103-", "IEL-artige T (CD8dim/CD8-)", "gd T", "CD4 Trm CD103+", "CD4 Gedaechtnis",
         "CD4 CD45RA+RO-", "Treg", "DP T", "NK", "ILC2 (CRTH2+)", "ILC3 NKp44+", "ILC NKp44- (ILC1/ILC3 NKp44-)", "nicht zuordenbar")
z <- list(); k8 <- K[gate == "T_CD8_TRM_CD69_CD103"]; n8 <- setNames(k8$N, k8$sublinie); n8 <- sapply(SUB, function(s) if (is.na(n8[s])) 0 else n8[[s]])
z[["CD8 TRM (gated) Zellen gesamt"]] <- sum(n8)
for (s in SUB) z[[sprintf("CD8 TRM (gated) Anteil %s (%%)", s)]] <- 100 * n8[[s]] / sum(n8)
z[["CD8 TRM (gated) Anteil CD4-Linie übrige (CD4 CD45RA+RO−, Treg) + DP (%)"]] <- 100 * (n8[["CD4 CD45RA+RO-"]] + n8[["Treg"]] + n8[["DP T"]]) / sum(n8)
z[["CD8 CD45RA+ (CD45RO−): Zellen gesamt"]] <- ra[1]; z[["CD8 CD45RA+ (CD45RO−): Anteil CD69+CD103+ (%)"]] <- 100 * ra[2] / ra[1]
for (g in names(G)) { k <- K[gate == g]; z[[sprintf("%s: Zellen gesamt", G[[g]][[3]])]] <- sum(k$N)
  for (s in SUB) z[[sprintf("%s: Anteil %s (%%)", G[[g]][[3]], s)]] <- if (s %in% k$sublinie) k[sublinie == s]$pct else 0 }
Py <- fread(file.path(OUT, "ADD_05_summary.csv"), encoding = "UTF-8")
Py[, r := sapply(kennwert, function(x) if (is.null(z[[x]])) NA_real_ else z[[x]])]
pr(sprintf("%d Zahlen, in R %d, max |Δ| %.2e", nrow(Py), sum(!is.na(Py$r)), max(abs(Py$r - Py$wert), na.rm = TRUE)),
   all(!is.na(Py$r)) && max(abs(Py$r - Py$wert)) < 1e-9)
erg <- c(erg, if (fehler == 0) "ALL CHECKS PASSED" else sprintf("%d ERRORS", fehler))
cat(erg, sep = "\n")
quit(status = if (fehler == 0) 0 else 1)
