# AV_83 - third check of the AV_81 workspace with CytoML/flowWorkspace: gate counts per sample against the gates.csv.
# Differences of single events at gate borders are expected (FlowKit and CytoML interpolate the transformation differently): tolerance 0.1 % per gate.
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "..", "common", "fapcfg.R"))
suppressMessages({ library(CytoML); library(flowWorkspace); library(data.table) })
wsp <- commandArgs(TRUE)[1]; G <- fread(sub("\\.wsp$", "_gates.csv", wsp))
ws <- open_flowjo_xml(wsp); grp <- setdiff(fj_ws_get_sample_groups(ws)$groupName, "All Samples")
fehler <- 0; n <- 0
for (g in unique(grp)) {
  # folder per group from the gates.csv (column ordner)
  pf <- unique(G[paste(gruppe, art) == g, ordner]); stopifnot(length(pf) == 1)
  gs <- flowjo_to_gatingset(ws, name = g, path = pf,
    execute = TRUE, emptyValue = FALSE, truncate_max_range = FALSE)
  st <- as.data.table(gs_pop_get_stats(gs, type = "count"))
  for (i in seq_len(nrow(st))) {
    pop <- basename(st$pop[i]); if (pop == "root") next
    sp <- c("Leukozyten CD45+" = "Leukozyten")[pop]; sp <- if (is.na(sp)) pop else sp
    z <- G[datei == sub("_[0-9]+$", "", st$sample[i])]; if (!nrow(z) || !(sp %in% names(z)) || is.na(z[[sp]])) next
    n <- n + 1; if (abs(st$count[i] - z[[sp]]) > max(1, ceiling(0.001 * z[[sp]]))) { fehler <- fehler + 1; cat("FEHLER", g, st$sample[i], pop, "CytoML", st$count[i], "AV_81", z[[sp]], "\n") }
  }
  cat(g, "geprüft\n")
}
cat(sprintf("\n%d Vergleiche, %d Abweichungen\n", n, fehler))
if (n == 0 || fehler > 0) quit(status = 1)
