# AN_R14 - independent check (R) of AN_14: fractions per sublineage counted again (sublineages checked by AN_R08), paired Wilcoxon, BH
suppressMessages(library(data.table)); SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R")); H <- fap_stage("nkt_analysis")
setwd(fap_stage("nkt_analysis"))
Z <- fread(file.path(H, "AN_08_zellen_sublinie.csv.gz")); PA <- fread(file.path(H, "AN_04_paare.csv")); Py <- fread(file.path(H, "AN_14_abundanz_ad0_ad1.csv"))
C <- dcast(Z[, .N, by = .(probe, sublinie)], probe ~ sublinie, value.var = "N", fill = 0); tot <- rowSums(C[, -1])
st <- rbindlist(lapply(Py$sublinie, function(s) { v <- if (s %in% names(C)) setNames(100 * C[[s]] / tot, C$probe) else setNames(rep(0, nrow(C)), C$probe); a <- v[PA$ad0]; b <- v[PA$ad1]
  data.table(sublinie = s, med_ad0_R = median(a), med_ad1_R = median(b), p_R = fap_wilcox(b, a)) }))
st[, q_R := p.adjust(p_R, "BH")]; M <- merge(st, Py, by = "sublinie")
cat(sprintf("max |Δ Median| %.1e; max |Δp| %.1e; max |Δq| %.1e; gleiche Signifikanz: %s\n", max(abs(c(M$med_ad0_R - M$median_ad0, M$med_ad1_R - M$median_ad1))), max(abs(M$p_R - M$p)), max(abs(M$q_R - M$q_bh)), all((M$q_R < .05) == (M$q_bh < .05))))
fap_rows("sublineages", nrow(st), nrow(Py), nrow(M)); fap_same("medians Ad0", M$med_ad0_R, M$median_ad0); fap_same("medians Ad1", M$med_ad1_R, M$median_ad1); fap_same("p", M$p_R, M$p); fap_same("q", M$q_R, M$q_bh)
fap_finish()
