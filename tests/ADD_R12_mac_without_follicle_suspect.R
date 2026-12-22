# ADD_R12 - independent R check of ADD_12: follicle flag from the share of B-like cells (NB_01) and transfer by donor and tissue, pairs rebuilt, paired Wilcoxon tests, r_rb,
# Spigelman associations, BH within the families. The readouts per sample themselves are checked in MAN_R01 and MSP_R01. Tolerance 1e-9.
suppressMessages(library(data.table))
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R"))
MAN <- fap_stage("mac_adenoma"); MSP <- fap_stage("mac_spigelman"); OUT <- file.path(fap_stage("additional"), "mac_without_follicle_suspect"); chr <- list(character = "spender")
P <- fread(file.path(fap_stage("nkt_analysis"), "AN_02_proben.csv"), colClasses = chr)[, spender := fap_pad(spender)]; B <- fread(file.path(fap_stage("nkt_bcells"), "NB_01_je_probe.csv"))
P <- merge(P[!(spender %in% fap_excluded_donors()), .(probe, spender, ad)], B[, .(probe, b = b_pct_L3)], by = "probe"); fap_ok("one NK/T sample per donor and tissue", !anyDuplicated(P[, .(spender, ad)]))
M <- fread(file.path(MSP, "MSP_01_proben.csv"), colClasses = chr)[kleine_probe == FALSE, .(probe, spender = fap_pad(spender), ad)]; fap_ok("one MAC sample per donor and tissue", !anyDuplicated(M[, .(spender, ad)]))
M <- merge(M, P[, .(spender, ad, b)], by = c("spender", "ad"), all.x = TRUE); M[, status := fifelse(is.na(b), "not evaluable in NK/T", fifelse(b >= 5, "follicle-suspect", "not suspect"))]
S <- fread(file.path(OUT, "ADD_12_sample_status.csv")); fap_rows("samples", nrow(M), nrow(S)); fap_ok("status of the samples", identical(M[order(probe), status], S[order(probe), status]))
VAR <- list(M, M[status != "follicle-suspect"]); names(VAR) <- c("main analysis", "without follicle-suspect")
rrb <- function(d) { d <- d[d != 0]; if (!length(d)) return(NA_real_); r <- rank(abs(d)); (sum(r[d > 0]) - sum(r[d < 0])) / sum(r) }
W <- fread(file.path(MAN, "MAN_01_je_probe.csv"), encoding = "UTF-8"); setkey(W, probe); Py <- fread(file.path(OUT, "ADD_12_adenoma_normal.csv"), encoding = "UTF-8")
A <- rbindlist(lapply(names(VAR), function(v) { k <- merge(VAR[[v]][ad == "Ad0", .(spender, p0 = probe)], VAR[[v]][ad == "Ad1", .(spender, p1 = probe)], by = "spender")
  rbindlist(lapply(unique(Py$kennwert), function(m) { a <- as.numeric(W[J(k$p0)][[m]]); b <- as.numeric(W[J(k$p1)][[m]]); o <- is.finite(a) & is.finite(b); a <- a[o]; b <- b[o]
    data.table(variante = v, kennwert = m, n_paare = sum(o), median_normal = median(a), median_adenom = median(b), r_rb = rrb(b - a), p = if (sum(o) >= 5) fap_wilcox(b, a) else NA_real_) })) }))
X <- merge(A, Py, by = c("variante", "kennwert"), suffixes = c("", "_py")); X[, q := p.adjust(p, "BH"), by = .(variante, familie, metrik)]
fap_rows("tests adenoma vs normal", nrow(X), nrow(A), nrow(Py)); for (k in c("n_paare", "median_normal", "median_adenom", "r_rb", "p")) fap_same(paste("adenoma vs normal:", k), X[[k]], X[[paste0(k, "_py")]]); fap_same("adenoma vs normal: q", X$q, X$q_bh)
KP <- fread(file.path(MSP, "MSP_01_klinik_je_spender.csv"), colClasses = chr)[, spender := fap_pad(spender)]; V <- fread(file.path(MSP, "MSP_01_werte_je_spender.csv"), colClasses = chr, encoding = "UTF-8")[, spender := fap_pad(spender)]
Q <- fread(file.path(OUT, "ADD_12_spigelman.csv"), encoding = "UTF-8"); setkey(V, bereich, metrik, endpunkt, gewebe)
Z <- rbindlist(lapply(seq_len(nrow(Q)), function(i) { q <- Q[i]; m <- VAR[[q$variante]]; s0 <- m[ad == "Ad0", spender]; s1 <- m[ad == "Ad1", spender]; ok <- if (q$gewebe == "normal") s0 else if (q$gewebe == "Adenom") s1 else intersect(s0, s1)
  d <- V[.(q$bereich, q$metrik, q$endpunkt, q$gewebe)][spender %in% ok]; x <- as.numeric(KP[match(d$spender, spender)][[q$parameter]]); y <- d$wert; o <- is.finite(x) & is.finite(y); x <- x[o]; y <- y[o]
  if (q$test == "spearman") { t <- suppressWarnings(cor.test(rank(x), rank(y))); list(n = length(y), effekt = unname(t$estimate), p = t$p.value) } else
    list(n = length(y), effekt = median(y[x == 1]) - median(y[x == 0]), p = suppressWarnings(wilcox.test(y[x == 1], y[x == 0], exact = FALSE, correct = TRUE)$p.value)) }))
Z <- cbind(Q[, .(variante, bereich, metrik, gewebe, parameter)], Z); Z[, q := p.adjust(p, "BH"), by = .(variante, bereich, metrik, gewebe, parameter)]
fap_rows("Spigelman tests", nrow(Z), nrow(Q)); for (k in c("n", "effekt", "p", "q")) fap_same(paste("Spigelman:", k), Z[[k]], Q[[k]])
fap_finish()
