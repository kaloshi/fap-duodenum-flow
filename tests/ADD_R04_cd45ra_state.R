# ADD_R04 - independent R check of ADD_04: readouts per sample from the FCS files (flowCore), paired Wilcoxon test, r_rb, bootstrap interval (same matrix), BH per variant,
# medians per run and Kruskal-Wallis across runs. Tolerance 1e-9.
suppressMessages({ library(data.table); library(flowCore) })
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R"))
V <- FAP_DATA; A <- fap_stage("nkt_analysis"); OUT <- file.path(fap_stage("additional"), "cd45ra_state"); DIAG <- fap_settings()$cd45ra_state; CL <- DIAG$diagnostic_cluster
CYt <- fread(fap_ref("NKT_THRESHOLDS")); CY <- setNames(CYt$schwelle, CYt$marker)
P <- fread(file.path(A, "AN_02_proben.csv"), colClasses = list(character = "spender")); EXCL <- fap_excluded_samples(P$probe, P$spender); Z <- fread(file.path(A, "AN_08_zellen_sublinie.csv.gz")); PA <- fread(file.path(A, "AN_04_paare.csv"))[!(ad0 %in% EXCL) & !(ad1 %in% EXCL)]
NF <- fread(file.path(fap_stage("nkt_final"), "NF_01_je_probe.csv")); FOL <- NF[follikel_verdacht == TRUE]$probe; U <- as.matrix(fread(file.path(fap_stage("nkt_final"), "NF_bootstrap_U.csv"), header = TRUE)); stopifnot(nrow(U) == 2000)
D <- rbindlist(lapply(seq_len(nrow(P)), function(i) { p <- P[i]; zz <- Z[probe == p$probe]
  fl <- Sys.glob(file.path(V, sprintf("NK_Run_%d_entmischt", p$run), "FCS", "FINAL_K", paste0(p$well, " *.fcs")))[1]
  X <- asinh(exprs(read.FCS(fl, transformation = FALSE, truncate_max_range = FALSE, emptyValue = FALSE))[zz$ev + 1, c("CD45RA", "CD45RO"), drop = FALSE] / 6000)
  ra <- X[, 1] > CY[["CD45RA"]]; ro <- X[, 2] > CY[["CD45RO"]]; t <- zz$sublinie == "CD8 Trm"; n <- sum(t); TT <- zz$ebene == "T"
  data.table(probe = p$probe, run = p$run, n_trm = n, n_T = sum(TT), n_cluster = sum(TT & zz$meta == CL),
             ra_pct_trm = if (n >= 30) 100 * sum(t & ra) / n else NA_real_, raro_pct_trm = if (n >= 30) 100 * sum(t & ra & !ro) / n else NA_real_) })); setkey(D, probe)
wil <- function(b, a) { d <- b - a; dz <- d[d != 0]; if (!length(dz)) return(1); ex <- length(dz) < 50 && !any(duplicated(abs(dz))) && length(dz) == length(d)
  suppressWarnings(wilcox.test(b, a, paired = TRUE, exact = ex, correct = TRUE)$p.value) }
rrb <- function(d) { d <- d[d != 0]; if (!length(d)) return(NA_real_); r <- rank(abs(d)); (sum(r[d > 0]) - sum(r[d < 0])) / sum(r) }
tp <- D[J(PA$ad0)]$n_cluster / D[J(PA$ad0)]$n_T + D[J(PA$ad1)]$n_cluster / D[J(PA$ad1)]$n_T; PT <- PA$spender[which.max(tp)]
VAR <- list(PA, "Sensitivität: ohne Follikel-Verdacht" = PA[!(ad0 %in% FOL) & !(ad1 %in% FOL)],
            "Laufdiagnostik: ohne Patient mit hoechstem Clusteranteil" = PA[spender != PT]); names(VAR)[1] <- sprintf("Hauptanalyse (%d Paare)", nrow(PA))
for (r in unlist(DIAG$leave_out_runs)) VAR[[sprintf("Laufdiagnostik: ohne Messlauf %d", r)]] <- PA[run != r]
K <- c(ra_pct_trm = "CD45RA+ (% CD8 Trm)", raro_pct_trm = "CD45RA+CD45RO− (% CD8 Trm)")
R <- rbindlist(lapply(names(VAR), function(v) { pa <- VAR[[v]]; rbindlist(lapply(names(K), function(k) { a <- D[J(pa$ad0)][[k]]; b <- D[J(pa$ad1)][[k]]; ok <- is.finite(a) & is.finite(b)
  a <- a[ok]; b <- b[ok]; d <- b - a; n <- length(a); bo <- sapply(1:2000, function(i) rrb(d[floor(U[i, 1:n] * n) + 1]))
  data.table(variante = v, kennwert = K[[k]], n = n, m0 = median(a), m1 = median(b), rrb = rrb(d), lo = quantile(bo, .025, type = 7, na.rm = TRUE), hi = quantile(bo, .975, type = 7, na.rm = TRUE), p = wil(b, a)) })) }))
R[, q := p.adjust(p, "BH"), by = variante]
Py <- fread(file.path(OUT, "ADD_04_tests.csv"), encoding = "UTF-8"); m <- merge(R, Py, by = c("variante", "kennwert")); setnames(m, c("p.x", "p.y"), c("p_r", "p_py"))
d <- max(abs(m$m0 - m$median_normal), abs(m$m1 - m$median_adenom), abs(m$rrb - m$r_rb), abs(m$lo - m$ki_unten), abs(m$hi - m$ki_oben), abs(m$p_r - m$p_py), abs(m$q - m$q_bh))
G <- setNames(NF$ad, NF$probe); LZ <- fread(file.path(OUT, "ADD_04_by_run.csv"), encoding = "UTF-8"); dl <- 0
for (k in names(K)) for (ad in c("Ad0", "Ad1")) { x <- D[G[probe] == ad & is.finite(get(k))]
  med <- x[, .(m = median(get(k))), by = run]; kp <- kruskal.test(x[[k]], factor(x$run))$p.value
  ll <- LZ[kennwert == K[[k]] & gewebe == (if (ad == "Ad0") "normal" else "Adenom")]
  dl <- max(dl, max(abs(med$m - as.numeric(ll[match(as.character(med$run), run)]$median))), abs(kp - as.numeric(ll[run == "Kruskal-Wallis P"]$median))) }
cat(sprintf("F6: %d rows compared; max |difference| (medians, r_rb, CI, P, q) %.2e; run diagnostics %.2e\n", nrow(m), d, dl)); ok <- nrow(m) == nrow(R) && nrow(m) == nrow(Py) && d < 1e-9 && dl < 1e-9
cat(if (ok) "ALL CHECKS PASSED\n" else "CHECK FAILED\n"); quit(status = if (ok) 0 else 1)
