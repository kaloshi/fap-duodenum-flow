# MSP_R03 - independent R check of MSP_02 (share of zeros, S3/S4, leave-one-run-out) and MSP_03 (runs with detection exact; own permutations within runs, tolerance 0.02 for p).
suppressMessages(library(data.table))
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R")); H <- fap_stage("mac_spigelman")
setwd(fap_stage("mac_spigelman"))
D <- fread(file.path(H, "MSP_03_run_diagnose.csv"))
W <- fread(file.path(H, "MSP_01_werte_je_spender.csv"), colClasses = list(character = "spender"))
KP <- fread(file.path(H, "MSP_01_klinik_je_spender.csv"), colClasses = list(character = "spender"))
PR <- unique(fread(file.path(H, "MSP_01_proben.csv"), colClasses = list(character = "spender"))[, .(spender, run)])
set.seed(13112026); B <- 20000
eff <- function(d, art) {
  if (art == "spearman") { if (nrow(d) < 10 || length(unique(d$y)) < 2 || length(unique(d$x)) < 2) return(NA_real_); return(unname(suppressWarnings(cor(d$x, d$y, method = "spearman")))) }
  a <- d$y[d$x == 0]; b <- d$y[d$x == 1]; if (length(a) < 5 || length(b) < 5) return(NA_real_); median(b) - median(a)
}
res <- rbindlist(lapply(seq_len(nrow(D)), function(i) {
  r <- D[i]
  w <- W[bereich == r$bereich & metrik == r$metrik & endpunkt == r$endpunkt & gewebe == r$gewebe]
  k <- KP[, .(spender, x = get(r$parameter), annahme_gelb, p1 = P1_summe)]
  d <- merge(merge(w, k, by = "spender"), PR, by = "spender"); setnames(d, "wert", "y"); d <- d[!is.na(x) & !is.na(y)]
  lo <- sapply(sort(unique(d$run)), function(k) eff(d[run != k], r$test))
  rx <- rank(d$x); ry <- rank(d$y); obs <- cor(rx, ry)
  pr <- replicate(B, { z <- rx; for (k in unique(d$run)) { j <- which(d$run == k); z[j] <- z[j][sample.int(length(j))] }; cor(z, ry) })
  data.table(i = i, n = nrow(d), anteil_null = mean(d$y == 0), S3 = eff(d[annahme_gelb == 0], r$test), S4 = eff(d[p1 > 0], r$test),
             lo_min = min(lo, na.rm = TRUE), lo_max = max(lo, na.rm = TRUE), runs_nz = uniqueN(d[y != 0, run]), rho = obs,
             p_perm = (1 + sum(abs(pr) >= abs(obs) - 1e-12)) / (1 + B))
}))
chk <- function(a, b) max(abs(a - b), na.rm = TRUE)
cat(sprintf("rows %d; n Δ %g; zero fraction Δ %.1e; S3 Δ %.1e; S4 Δ %.1e; LORO min Δ %.1e, max Δ %.1e; runs with detection equal %d/%d; ρ(ranks) Δ %.1e\n",
            nrow(res), chk(res$n, D$n), chk(res$anteil_null, D$anteil_null), chk(res$S3, D$S3_effekt), chk(res$S4, D$S4_effekt),
            chk(res$lo_min, D$LORO_effekt_min), chk(res$lo_max, D$LORO_effekt_max), sum(res$runs_nz == D$runs_mit_nachweis), nrow(D), chk(res$rho, D$rho_raenge)))
dp <- abs(res$p_perm - D$p_innerhalb_run)
cat(sprintf("permutation within run: max |Δp| %.4f (tolerance 0.02); flag run-driven equal %d/%d\n", max(dp),
            sum((res$p_perm >= 0.10 | res$runs_nz <= 3) == D$run_getragen_verdacht), nrow(D)))
grenz <- which((res$p_perm >= 0.10 | res$runs_nz <= 3) != D$run_getragen_verdacht)
if (length(grenz)) print(cbind(D[grenz, .(endpunkt, gewebe, parameter, p_innerhalb_run)], p_R = res$p_perm[grenz]))
stopifnot(max(dp) <= 0.02, chk(res$anteil_null, D$anteil_null) < 1e-12, all(res$runs_nz == D$runs_mit_nachweis), chk(res$S3, D$S3_effekt) < 1e-9, chk(res$lo_min, D$LORO_effekt_min) < 1e-9)
cat("CHECK PASSED\n")
