# NB_R02 - R check of NB_02 (share of B-like cells adenoma vs normal, paired; vs Spigelman P1/P5 per tissue). Input: counts of NB_01 (checked by NB_R01).
suppressMessages(library(data.table))
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R")); H <- fap_stage("nkt_bcells"); V <- FAP_DATA
setwd(fap_stage("nkt_bcells"))
N <- fread(file.path(H, "NB_01_je_probe.csv"), colClasses = list(character = "spender")); N[, spender := formatC(as.integer(spender), width = 4, flag = "0")]
N[, b := 100 * n_b_aehnlich / (n_lin_neg + n_b_aehnlich)]; N[, g := fifelse(ad == "Ad0", "normal", "Adenom")]
EXCL <- fap_excluded_samples(N$probe, N$spender)
PA <- fread(file.path(fap_stage("nkt_analysis"), "AN_04_paare.csv"))[!(ad0 %in% EXCL) & !(ad1 %in% EXCL)]
a <- N$b[match(PA$ad0, N$probe)]; bb <- N$b[match(PA$ad1, N$probe)]
out <- list(data.table(test = "Ad1 vs Ad0 gepaart (Wilcoxon)", n = length(a), effekt = median(bb - a), p = fap_wilcox(bb, a)))
KP <- fread(file.path(fap_stage("nkt_spigelman"), "SP_01_klinik_je_spender.csv"), colClasses = list(character = "spender"))
N0 <- N[!(spender %in% fap_excluded_donors())]
for (gw in c("normal", "Adenom", "Δ Adenom − normal")) {
  s <- if (gw == "Δ Adenom − normal") merge(N0[g == "Adenom", .(spender, x = b)], N0[g == "normal", .(spender, y = b)], by = "spender")[, .(spender, v = x - y)] else N0[g == gw, .(spender, v = b)]
  s <- merge(s, KP, by = "spender")
  for (par in c("P1_summe", "P5_anzahl_polypen")) { ct <- suppressWarnings(cor.test(s[[par]], s$v, method = "spearman", exact = FALSE))
    out[[length(out) + 1]] <- data.table(test = sprintf("B %% L3 ~ %s (%s)", par, gw), n = nrow(s), effekt = unname(ct$estimate), p = ct$p.value) }
}
R <- rbindlist(out); P <- fread(file.path(H, "NB_02_F2_gewebe_spigelman.csv")); M <- merge(R, P, by = "test")
cat(sprintf("question 2: %d tests compared; n equal %d; max |Δeffect| %.1e; max |Δp| %.1e\n", nrow(M), sum(M$n.x == M$n.y), max(abs(M$effekt.x - M$effekt.y)), max(abs(M$p.x - M$p.y))))
stopifnot(nrow(M) == 7, all(M$n.x == M$n.y), max(abs(M$effekt.x - M$effekt.y)) < 1e-9, max(abs(M$p.x - M$p.y)) < 1e-9); cat("CHECK PASSED\n")
