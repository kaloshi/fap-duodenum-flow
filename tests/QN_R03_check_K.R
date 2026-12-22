# QN_R03 - independent check (R/flowCore) of QN_03: FINAL_K = FINAL (I+K)^-1 on markers and AF, other columns and number of events equal
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R"))
suppressMessages({ library(flowCore); library(jsonlite) })
a <- commandArgs(TRUE); St <- fromJSON(a[1]); fehler <- 0; n <- 0; dmax <- 0
for (q in a[-1]) {
  for (f in list.files(q, "\\.fcs$", full.names = TRUE)) {
    g <- file.path(sub("/FINAL$", "/FINAL_K", q), basename(f))
    X <- exprs(read.FCS(f, transformation = FALSE, truncate_max_range = FALSE)); Y <- exprs(read.FCS(g, transformation = FALSE, truncate_max_range = FALSE))
    NAM <- setdiff(colnames(X), c("FSC-A", "FSC-H", "FSC-W", "SSC-A", "SSC-H", "SSC-W", "TIME", "AF Index"))
    K <- matrix(0, length(NAM), length(NAM), dimnames = list(NAM, NAM)); for (i in seq_len(nrow(St$eintraege))) K[St$eintraege$quelle[i], St$eintraege$ziel[i]] <- St$eintraege$k[i]
    soll <- X[, NAM] %*% solve(diag(length(NAM)) + K)
    d <- max(abs(Y[, NAM] - soll) / (1 + abs(soll))); rest <- setdiff(colnames(X), NAM)
    ok <- nrow(X) == nrow(Y) && d < 1e-5 && isTRUE(all.equal(unname(X[, rest]), unname(Y[, rest]), tolerance = 1e-6))
    n <- n + 1; dmax <- max(dmax, d); if (!ok) { fehler <- fehler + 1; cat("ERROR", g, d, "\n") }
  }
}
cat(sprintf("QN_R03: %d files checked, %d errors, max. rel. deviation, markers %.1e (Float32)\n", n, fehler, dmax))
if (n == 0 || fehler > 0) { cat("CHECK FAILED\n"); quit(status = 1) }; cat("CHECK PASSED\n")
