# ADD_R08 - independent R check of ADD_08: lineage percentages per sample counted again from the cell table, pairs rebuilt from the sample list, paired Wilcoxon test, r_rb,
# bootstrap interval (same matrix), BH per variant, zeros per run; workbook = tests. Tolerance 1e-9.
suppressMessages(library(data.table))
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R"))
A <- fap_stage("nkt_analysis"); NFD <- fap_stage("nkt_final"); OUT <- file.path(fap_stage("additional"), "t_lineages_pct_t")
Z <- fread(file.path(A, "AN_08_zellen_sublinie.csv.gz")); P <- fread(file.path(A, "AN_02_proben.csv"), colClasses = list(character = "spender")); P[, spender := fap_pad(spender)]
NB <- fread(file.path(fap_stage("nkt_bcells"), "NB_01_je_probe.csv")); U <- as.matrix(fread(file.path(NFD, "NF_bootstrap_U.csv"), header = TRUE))
fap_ok("one row per cell and sample", !anyDuplicated(Z[, .(probe, ev)]) && !anyDuplicated(P$probe) && setequal(Z$probe, P$probe))
P <- P[!(spender %in% fap_excluded_donors())]
LIN <- c("CD8", "CD4", "gd T", "IEL-artige T (CD8dim/CD8-)", "DP T"); TT <- Z[ebene == "T" & probe %in% P$probe]; fap_ok("lineages", all(TT$linie %in% LIN))
W <- TT[, c(list(n_T = .N), setNames(lapply(LIN, function(l) 100 * sum(linie == l) / .N), LIN)), by = probe]; W <- merge(W, P[, .(probe, run, spender, ad)], by = "probe"); setkey(W, probe)
Py <- fread(file.path(OUT, "ADD_08_per_sample.csv"), encoding = "UTF-8"); setkey(Py, probe)
fap_rows("samples", nrow(W), nrow(Py), nrow(P)); fap_ok("sample codes, run and tissue", identical(W$probe, Py$probe) && all(W$run == Py$run) && all(W$ad == Py$ad))
for (l in c("n_T", LIN)) fap_same(paste("values per sample:", l), W[[l]], Py[[l]])
fap_same("sum of the lineages", rowSums(as.matrix(W[, ..LIN])), rep(100, nrow(W)))
K <- merge(W[ad == "Ad0", .(spender, ad0 = probe, run0 = run)], W[ad == "Ad1", .(spender, ad1 = probe, run1 = run)], by = "spender")   # pairs from the sample list, not from AN_04
PA <- fread(file.path(A, "AN_04_paare.csv"))[ad0 %in% P$probe & ad1 %in% P$probe]
fap_ok("pairs", !anyDuplicated(K$spender) && all(K$run0 == K$run1) && setequal(paste(K$ad0, K$ad1), paste(PA$ad0, PA$ad1)))
FOL <- NB[probe %in% P$probe & b_pct_L3 >= 5]$probe
rrb <- function(d) { d <- d[d != 0]; if (!length(d)) return(NA_real_); r <- rank(abs(d)); (sum(r[d > 0]) - sum(r[d < 0])) / sum(r) }
VAR <- list(PA, PA[!(ad0 %in% FOL) & !(ad1 %in% FOL)]); names(VAR) <- c(sprintf("Hauptanalyse (%d Paare)", nrow(PA)), "Sensitivität: ohne Follikel-Verdacht")   # order of the pairs as in Python (bootstrap)
R <- rbindlist(lapply(names(VAR), function(v) rbindlist(lapply(LIN, function(l) { a <- W[J(VAR[[v]]$ad0)][[l]]; b <- W[J(VAR[[v]]$ad1)][[l]]; d <- b - a; n <- length(d)
  bo <- apply(U, 1, function(u) rrb(d[floor(u[1:n] * n) + 1])); q <- if (all(is.na(bo))) c(NA_real_, NA_real_) else quantile(bo, c(.025, .975), type = 7, na.rm = TRUE)
  data.table(variante = v, linie = l, n_paare = n, median_normal = median(a), median_adenom = median(b), median_diff = median(d), adenom_hoeher = sum(d > 0), r_rb = rrb(d), ki_unten = q[[1]], ki_oben = q[[2]], p = fap_wilcox(b, a)) }))))
R[, q_bh := p.adjust(p, "BH"), by = variante]
Pt <- fread(file.path(OUT, "ADD_08_tests.csv"), encoding = "UTF-8"); fap_rows("tests", nrow(R), nrow(Pt)); fap_ok("order of the tests", identical(R$variante, Pt$variante) && identical(R$linie, Pt$linie))
for (k in setdiff(names(R), c("variante", "linie"))) fap_same(paste("tests:", k), R[[k]], Pt[[k]])
N0 <- fread(file.path(OUT, "ADD_08_zeros_by_run.csv"), encoding = "UTF-8"); M <- melt(W[, c("probe", "run", LIN), with = FALSE], id.vars = c("probe", "run"), variable.name = "linie", variable.factor = FALSE)[, .(z = mean(value == 0), m = median(value)), by = .(run, linie)]
N0 <- merge(N0, M, by = c("run", "linie")); fap_rows("zeros per run", nrow(N0), nrow(M)); fap_same("share of zeros per run", N0$anteil_null, N0$z); fap_same("median per run", N0$median, N0$m)
fap_finish()
