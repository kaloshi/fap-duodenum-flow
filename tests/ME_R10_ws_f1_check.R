# ME_R10 - check of WS_F1: every column equals its source (WS or WS_AF by the choice recalculated in ME_R09), same number of events.
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R"))
setwd(fap_stage("mac_unmixing"))
suppressMessages({ library(flowCore); library(data.table) })
V <- FAP_DATA; A <- fap_stage("mac_unmixing")
w <- fread(file.path(A, "ME_R09_af_wahl.csv")); afm <- w[wahl_R == "WS_AF", marker]
lies <- function(f) exprs(read.FCS(f, transformation = FALSE, truncate_max_range = FALSE))
n <- 0; fehler <- 0
for (r in unlist(fap_runs("mac_reference"))) for (sub in c("FCS", "FCS_ungefaerbt_B")) for (f1 in sort(Sys.glob(file.path(V, sprintf("MAC_Run_%d_entmischt/%s/WS_F1/*.fcs", r, sub))))) {
  b <- basename(f1); X <- lies(f1); W <- lies(file.path(dirname(dirname(f1)), "WS", b)); Af <- lies(file.path(dirname(dirname(f1)), "WS_AF", b))
  for (cc in colnames(X)) { quelle <- if (cc %in% c(afm, "AF", "AF Index")) Af else W
    if (nrow(X) != nrow(quelle) || max(abs(X[, cc] - quelle[, cc]) / pmax(abs(quelle[, cc]), 1)) > 1e-6) { fehler <- fehler + 1; cat("Abweichung", b, cc, "\n") } }
  n <- n + 1 }
cat(sprintf("WS_F1: %d files checked, %d deviations\n", n, fehler))
fap_ok("all columns of all files", n > 0 && fehler == 0)
fap_finish()
