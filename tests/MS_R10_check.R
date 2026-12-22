# MS_R10 - independent R check of MS_10 (final assignment),
# cells from MS_06_zellen.csv.gz (fine clusters) and MS_00c (n_cd45_probe), fractions per sample recalculated; compared with MS_10_je_probe.csv.
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R"))
suppressMessages({ library(data.table) })
setwd(fap_stage("mac_stage2_reference"))
ZU <- rbindlist(lapply(fap_decision("mac_fine_clusters.yml")$fine_clusters, function(d) data.table(hl = d$lineage, sub = d$subset)), idcol = "fein")
stopifnot(!anyDuplicated(ZU$fein))
C <- fread("MS_06_zellen.csv.gz"); X <- fap_parquet("MS_00c_eingang.parquet", c("probe", "ev", "n_cd45_probe"))
stopifnot(all(C$probe == X$probe), all(C$ev == X$ev)); C[, n45 := X$n_cd45_probe]
C <- merge(C[, .(i = .I, probe, ev, gewicht, komp, fein, hl0 = hauptlinie, sub0 = subset, n45)], ZU, by = "fein", all.x = TRUE)[order(i)]
stopifnot(setequal(unique(C[!is.na(fein) & fein != ""]$fein), ZU$fein))
C[is.na(hl), `:=`(hl = hl0, sub = sub0)]; C[komp == "Granulozyten", sub := "Granulozyten (CD16+ CD11b+; Gating-Herkunft offen)"]
# Abgleich Zellebene
P10 <- fread("MS_10_zellen.csv.gz"); stopifnot(all(P10$probe == C$probe), all(P10$ev == C$ev))
cat(sprintf("cells: %d, main lineage equal %d, Subset equal %d\n", nrow(C), sum(P10$hauptlinie == C$hl), sum(P10$subset == C$sub)))
# fractions per sample
tot <- C[, .(tot = sum(gewicht)), by = probe]; kom <- C[komp %in% c("B", "Myeloid"), .(kt = sum(gewicht)), by = .(probe, komp)]
mac <- C[hl == "Macrophages", .(mt = sum(gewicht)), by = probe]
S <- C[, .(n_gew = sum(gewicht), n_roh = .N), by = .(probe, komp, hl, sub)]
S <- merge(CJ(probe = unique(C$probe), k = unique(S[, paste(komp, hl, sub, sep = "|")])), S[, .(probe, k = paste(komp, hl, sub, sep = "|"), n_gew, n_roh)], by = c("probe", "k"), all.x = TRUE)
S[is.na(n_gew), `:=`(n_gew = 0, n_roh = 0)]; S[, c("komp", "hl", "sub") := tstrsplit(k, "|", fixed = TRUE)]
S <- merge(merge(merge(S, tot, by = "probe"), kom, by = c("probe", "komp"), all.x = TRUE), mac, by = "probe", all.x = TRUE)
S[, `:=`(pl = 100 * n_gew / tot, pk = 100 * n_gew / kt, pm = ifelse(hl == "Macrophages", 100 * n_gew / mt, NA_real_))]
P <- fread("MS_10_je_probe.csv")[ebene_tabelle == "subset"]
M <- merge(P, S, by.x = c("probe", "komp", "hauptlinie", "subset"), by.y = c("probe", "komp", "hl", "sub"))
cat(sprintf("sample×subset Python %d / R %d / shared %d\n", nrow(P), nrow(S), nrow(M)))
d <- function(a, b) max(abs(a - b), na.rm = TRUE)
cat(sprintf("max |Δ| n_gew %.2e, n_roh %d, %%leuko %.2e, %%comp %.2e, %%mac %.2e, NA pattern equal %s\n", d(M$n_gew.x, M$n_gew.y), as.integer(d(M$n_roh.x, M$n_roh.y)),
  d(M$pct_leukozyten, M$pl), d(M$pct_kompartiment, M$pk), d(M$pct_makrophagen, M$pm), all(is.na(M$pct_makrophagen) == is.na(M$pm))))
k5 <- C[, .(k = n45[1] < 500), by = probe]; cat(sprintf("small samples R %d / Python %d\n", sum(k5$k), uniqueN(P[kleine_probe == TRUE]$probe)))
G <- S[probe %in% k5[k == FALSE]$probe, .(med = median(pl)), by = .(komp, hl, sub)]
Q <- fread("MS_10_gepoolt.csv")[ebene_tabelle == "subset"]; QQ <- merge(Q, G, by.x = c("komp", "hauptlinie", "subset"), by.y = c("komp", "hl", "sub"))
cat(sprintf("Median %%leuko (samples >= 500): %d Subsets, max |Δ| %.2e\n", nrow(QQ), d(QQ$median_pct_leuko, QQ$med)))
fwrite(M, "MS_R10_vergleich.csv")
fap_rows("sample x subset", nrow(P), nrow(S), nrow(M)); fap_same("weighted counts", M$n_gew.x, M$n_gew.y, 1e-6); fap_same("raw counts", M$n_roh.x, M$n_roh.y, 0); fap_same("% leukocytes", M$pct_leukozyten, M$pl)
fap_same("% compartment", M$pct_kompartiment, M$pk); fap_same("% macrophages", M$pct_makrophagen, M$pm); fap_ok("small samples", sum(k5$k) == uniqueN(P[kleine_probe == TRUE]$probe)); fap_same("pooled medians", QQ$median_pct_leuko, QQ$med)
fap_finish()
