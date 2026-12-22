# MB_R03 - check of MB_03: GATE2 = V3_AF, only viability = V3_WLS, column by column
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R"))
setwd(fap_stage("mac_base"))
suppressMessages(library(flowCore)); V <- FAP_DATA
lies <- function(p) exprs(read.FCS(p, transformation = FALSE, truncate_max_range = FALSE)); n <- 0; abw <- 0; n_soll <- 0
for (run in fap_runs("mac")) for (sub in c("FCS", "FCS_ungefaerbt_B")) { E <- file.path(V, sprintf("MAC_Run_%d_entmischt", run), sub)
  n_soll <- n_soll + length(list.files(file.path(E, "V3_AF"), "\\.fcs$"))   # one GATE2 file per V3_AF file
  for (f in list.files(file.path(E, "GATE2"), "\\.fcs$")) { G <- lies(file.path(E, "GATE2", f)); A <- lies(file.path(E, "V3_AF", f)); W <- lies(file.path(E, "V3_WLS", f))
    stopifnot(identical(colnames(G), colnames(A)), nrow(G) == nrow(A))
    for (m in colnames(G)) { q <- if (m == "Viability") W[, m] else A[, m]; abw <- abw + sum(abs(G[, m] - q) > 1e-6 * pmax(abs(q), 1)) }; n <- n + 1 } }
cat(sprintf("R check MB_03: %d GATE2 files, deviating values %d\n", n, abw)); fap_rows("files GATE2 / V3_AF", n, n_soll); fap_ok("all values", abw == 0)
fap_finish()
