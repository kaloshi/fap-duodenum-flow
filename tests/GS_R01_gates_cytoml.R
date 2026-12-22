# GS_R01 - second, independent reading of the manual gating (CytoML/flowWorkspace): membership in the last gate (lymphocytes) per stained sample,
# compared event by event with FlowKit (GS_01_mitglied) and with the FlowJo counts
suppressMessages({ library(CytoML); library(flowWorkspace); library(data.table); library(reticulate) })
# several workspaces possible
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R")); H <- fap_stage("nkt_gating")
setwd(fap_stage("nkt_gating"))
V <- FAP_DATA; dir.create(file.path(H, "GS_R01_mitglied"), showWarnings = FALSE)
np <- import("numpy"); erg <- list()
for (wsp in commandArgs(TRUE)) {
ws <- open_flowjo_xml(wsp); grp <- unique(fj_ws_get_sample_groups(ws)$groupName); grp <- grp[grepl(" gefärbt$", grp)]
for (g in grp) {
  run <- as.integer(sub("^Run (\\d).*", "\\1", g))
  gs <- flowjo_to_gatingset(ws, name = g, path = file.path(V, sprintf("NK_Run_%d_entmischt", run), "FlowJo_G2P2_187_DT", "gefaerbt"),
                            execute = TRUE, emptyValue = FALSE, truncate_max_range = FALSE)
  for (s in sampleNames(gs)) {
    gh <- gs[[s]]; nodes <- gs_get_pop_paths(gs, path = "full"); letzt <- nodes[which.max(lengths(strsplit(nodes, "/")))]
    m <- gh_pop_get_indices(gh, letzt); datei <- sub("_[0-9]+$", "", s)
    fk <- as.logical(np$load(file.path(H, "GS_01_mitglied", paste0(gsub("[^[:alnum:]_.-]+", "_", g), "__", datei, ".npy"))))
    stopifnot(length(fk) == length(m)); writeLines(as.character(which(m) - 1L), file.path(H, "GS_R01_mitglied", paste0(sprintf("Run%d_", run), substr(datei, 1, 3), ".txt")))
    erg[[length(erg) + 1]] <- data.table(gruppe = g, datei = datei, n_cytoml = sum(m), n_flowkit = sum(fk), nur_cytoml = sum(m & !fk), nur_flowkit = sum(fk & !m))
  }
  cat(g, "done\n")
}
}
E <- rbindlist(erg); fwrite(E, file.path(H, "GS_R01_abgleich.csv"))
E[, rel := (nur_cytoml + nur_flowkit) / pmax(n_cytoml, 1)]
cat(sprintf("%d samples; cells in one reading only: Median %.4f, max %.4f (relative to CytoML); exactly equal: %d\n", nrow(E), median(E$rel), max(E$rel), sum(E$rel == 0)))
fap_ok("cells found by only one program at most 1 % per sample", nrow(E) > 0 && max(E$rel) <= 0.01)
fap_finish()
