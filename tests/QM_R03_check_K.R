# QM_R03 - independent check of QM_03 in R/flowCore. K is read from the TEXT export of the page, not from the JSON written by Python.
# Expected: WS_F1_K = WS_F1 solve(I+K) on the 33 markers; other columns and number of events equal. Usage: Rscript QM_R03_check_K.R <export.txt> <target version>
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R"))
setwd(fap_stage("mac_qc"))
suppressMessages({ library(flowCore) })
a <- commandArgs(TRUE); V <- FAP_DATA
MK <- rownames(read.csv(fap_ref("MAC_SPECTRA_V3"), row.names = 1, check.names = FALSE))
z <- readLines(a[1], encoding = "UTF-8"); m <- regmatches(z, regexec("\\| (\\S+) – (\\S+) \\| k = (\\S+) \\| vorher", z)); m <- m[lengths(m) == 4]
K <- matrix(0, length(MK), length(MK), dimnames = list(MK, MK)); for (x in m) K[x[3], x[2]] <- as.numeric(x[4])
cat(sprintf("R reads %d entries from the text\n", length(m))); MI <- solve(diag(length(MK)) + K)
lies <- function(f) exprs(read.FCS(f, transformation = FALSE, truncate_max_range = FALSE))
n <- 0; fehler <- 0; dmax <- 0
for (r in fap_runs("mac")) for (sub in c("FCS", "FCS_ungefaerbt_B")) for (f in sort(Sys.glob(file.path(V, sprintf("MAC_Run_%d_entmischt/%s/WS_F1/*.fcs", r, sub))))) {
  g <- file.path(dirname(dirname(f)), a[2], basename(f)); X <- lies(f); Y <- lies(g)
  soll <- X[, MK] %*% MI; d <- max(abs(Y[, MK] - soll) / (1 + abs(soll))); rest <- setdiff(colnames(X), MK)
  ok <- nrow(X) == nrow(Y) && identical(colnames(X), colnames(Y)) && d < 1e-5 && isTRUE(all.equal(unname(X[, rest]), unname(Y[, rest]), tolerance = 1e-7))
  n <- n + 1; dmax <- max(dmax, d); if (!ok) { fehler <- fehler + 1; cat("ERROR", g, d, "\n") } }
cat(sprintf("QM_R03: %d files checked, %d errors, max. rel. deviation, markers %.1e (Float32)\n", n, fehler, dmax))
if (n == 0 || fehler > 0) { cat("CHECK FAILED\n"); quit(status = 1) }; cat("CHECK PASSED\n")
