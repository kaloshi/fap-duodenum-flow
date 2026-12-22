# AN_R15 - independent check (R/flowCore) of AN_15: readouts (median arcsinh per sample and sublineage, >= 30 cells) from the FCS files, paired Wilcoxon, BH over all tests
suppressMessages({ library(flowCore); library(data.table) })
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R")); H <- fap_stage("nkt_analysis"); V <- FAP_DATA
setwd(fap_stage("nkt_analysis"))
Z <- fread(file.path(H, "AN_08_zellen_sublinie.csv.gz")); P <- fread(file.path(H, "AN_02_proben.csv")); PA <- fread(file.path(H, "AN_04_paare.csv")); Py <- fread(file.path(H, "AN_15_expression_ad0_ad1.csv"))
FOX <- c("FOXP3", "CXCR5", "CD223", "GranzymeB"); FOXP <- fap_artefact_samples(); MARK <- unique(Py$marker); SU <- unique(Py$sublinie); K <- list()
for (i in seq_len(nrow(P))) { p <- P[i]; zz <- Z[probe == p$probe]
  X <- exprs(read.FCS(list.files(file.path(V, sprintf("NK_Run_%d_entmischt", p$run), "FCS", "FINAL_K"), paste0("^", p$well, " "), full.names = TRUE), transformation = FALSE, truncate_max_range = FALSE))
  A <- asinh(X[zz$ev + 1L, MARK, drop = FALSE] / 6000)
  for (s in intersect(SU, unique(zz$sublinie))) { w <- zz$sublinie == s; if (sum(w) >= 30) { v <- apply(A[w, , drop = FALSE], 2, median); if (p$probe %in% FOXP) v[FOX[FOX %in% names(v)]] <- NA
    K[[length(K) + 1]] <- data.table(probe = p$probe, sublinie = s, marker = names(v), wert = v) } } }
K <- rbindlist(K); W <- dcast(K, probe + sublinie ~ marker, value.var = "wert"); st <- list()
for (s in SU) { Ws <- W[sublinie == s]; for (m in unique(Py[sublinie == s, marker])) {
  v <- setNames(Ws[[m]], Ws$probe); ok <- PA$ad0 %in% names(v) & PA$ad1 %in% names(v); ok[ok] <- is.finite(v[PA$ad0[ok]]) & is.finite(v[PA$ad1[ok]])
  a <- v[PA$ad0[ok]]; b <- v[PA$ad1[ok]]; st[[length(st) + 1]] <- data.table(sublinie = s, marker = m, n_R = sum(ok), med_d_R = median(b - a), p_R = fap_wilcox(b, a)) } }
St <- rbindlist(st); St[, q_R := p.adjust(p_R, "BH")]; M <- merge(St, Py, by = c("sublinie", "marker"))
cat(sprintf("%d tests; n_paare equal: %s; max |Δ median difference| %.1e; max |Δp| %.1e; max |Δq| %.1e; same significance (q < 0.05): %s; R q<0.05: %d, Python: %d\n",
            nrow(M), all(M$n_R == M$n_paare), max(abs(M$med_d_R - M$median_diff_asinh)), max(abs(M$p_R - M$p)), max(abs(M$q_R - M$q_bh)), all((M$q_R < .05) == (M$q_bh < .05)), sum(M$q_R < .05), sum(M$q_bh < .05)))
fwrite(M, file.path(H, "AN_R15_abgleich.csv"))
fap_rows("tests", nrow(St), nrow(Py), nrow(M)); fap_same("pairs", M$n_R, M$n_paare, 0); fap_same("median difference", M$med_d_R, M$median_diff_asinh); fap_same("p", M$p_R, M$p); fap_same("q", M$q_R, M$q_bh)
fap_finish()
