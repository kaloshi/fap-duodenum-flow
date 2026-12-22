# MS_R11 - independent R check of MS_11 (additional category CD45-negative plasma cells) and share of IgA+ IgM+ double positives (artefact measure).
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R"))
suppressMessages({ library(data.table) })
setwd(fap_stage("mac_stage2")); K <- fap_stage("mac_stage1")
E <- fap_parquet(file.path(K, "MK_01_ereignisse.parquet"), c("probe", "ev", "run", "gewicht", "cd45_flowjo", "CD38", "IgA", "IgM", "CD138", "CD64", "CD14"))
Z <- fread(file.path(K, "MK_03_zuordnung.csv.gz")); L <- fap_parquet(file.path(K, "MH_02_ld_ereignisse.parquet"))
stopifnot(all(Z$probe == E$probe), all(Z$ev == E$ev), all(L$probe == E$probe), all(L$ev == E$ev))
for (m in c("CD38", "IgA", "IgM", "CD138", "CD64", "CD14")) { cf <- sapply(fap_runs("mac"), function(r) { k <- fread(sprintf("%s/MK_02_run%d_kofaktoren.csv", K, r)); k$kofaktor[k$V1 == m] }); set(E, j = m, value = asinh(E[[m]] / cf[match(E$run, fap_runs("mac"))])) }
pcl <- E$CD38 >= 2.8 & (E$IgA >= 3 | E$IgM >= 3 | E$CD138 >= 1.5) & E$CD64 < 2 & E$CD14 < 2.5
dec <- fap_decision("mac_stage1_clusters.yml")$exclude; raus <- unlist(lapply(names(dec), function(r) paste(r, unlist(dec[[r]]))))
for (r in intersect(unlist(fap_cohort()$runs$mac_projected), fap_runs("mac"))) { d <- fread(file.path(fap_stage("mac_projection"), "stage1", "MP1_03_decisions.csv")); raus <- c(raus, paste(r, d[decision == "exclude", cluster])) }
ex <- paste(E$run, Z$cluster) %in% raus | E$probe %in% unlist(fap_cohort()$mac_not_evaluable_samples)
b <- E$cd45_flowjo & Z$klasse == "Leukozyt" & !Z$leuko & !ex & pcl; s <- b & !as.logical(L$ld)
cat(sprintf("Kandidaten %d, LD tot %d, Kategorie %d (gewichtet %.1f)\n", sum(b), sum(b & as.logical(L$ld)), sum(s), sum(E$gewicht[s])))
X <- E[s]; P <- fread("MS_11_ereignisse.csv.gz"); stopifnot(nrow(P) == nrow(X)); cat("events identical:", all(paste(P$probe, P$ev) == paste(X$probe, X$ev)), "\n")
J <- fread("MS_11_je_probe.csv"); R <- X[, .(n = sum(gewicht)), by = probe]; M <- merge(J, R, by = "probe", all.x = TRUE); M[is.na(n), n := 0]
cat(sprintf("per sample max |Δ| %.2e\n", max(abs(M$pc_cd45neg_verdacht - M$n))))
C <- fread("MS_10_zellen.csv.gz")[hauptlinie == "Plasma cells", .(probe, ev)]; pc <- E[C, on = .(probe, ev)]
dp <- function(d) 100 * mean(d$IgA >= 3 & d$IgM >= 3)
cat(sprintf("IgA>=3 & IgM>=3: Zusatz %.1f %% | finale PC %.1f %%\n", dp(X), dp(pc)))
fap_ok("events", nrow(P) == nrow(X) && all(paste(P$probe, P$ev) == paste(X$probe, X$ev))); fap_same("counts per sample", M$pc_cd45neg_verdacht, M$n, 1e-6)
fap_finish()
