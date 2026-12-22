# MH_R01 - independent R check of the live/dead workspace with CytoML: counts of Single Cells and of the CD45 gate per stained sample.
# Single Cells can differ by up to about one per cent between Python and CytoML (events above the display range outside the CD45 gate); the CD45 gate itself agrees.
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R"))
setwd(fap_stage("mac_stage1_reference"))
suppressMessages({ library(CytoML); library(flowWorkspace); library(flowCore); library(data.table) })
ws <- open_flowjo_xml(fap_ref("MAC_WSP_LD")); basis <- FAP_DATA; erg <- list()
for (r in fap_runs("mac_reference")) { g <- unique(grep(sprintf("^MAC Run %d .* gefärbt$", r), fj_ws_get_sample_groups(ws)$groupName, value = TRUE))
  gs <- flowjo_to_gatingset(ws, name = g, path = sprintf("%s/MAC_Run_%d_entmischt/FlowJo_WS_F1_K1220V/gefaerbt", basis, r), execute = TRUE, emptyValue = FALSE, truncate_max_range = FALSE)
  st <- as.data.table(gs_pop_get_stats(gs, c("/Singlets/Single Cells", "/Singlets/Single Cells/CD45+ Ihr Gate")))
  fl <- sapply(sampleNames(gs), function(sn) sum(exprs(cytoframe_to_flowFrame(gh_pop_get_data(gs[[sn]], "root")))[, "CD45_Ihr_Gate"] > 0.5))
  erg[[r]] <- merge(dcast(st, sample ~ pop, value.var = "count"), data.table(sample = names(fl), flag = fl), by = "sample")[, run := r] }
E <- rbindlist(erg); setnames(E, c("/Singlets/Single Cells", "/Singlets/Single Cells/CD45+ Ihr Gate"), c("single_cells_R", "cd45_R"))
E[, probe := sprintf("R%d_%s", run, substr(sample, 1, 3))]
P <- fread("MH_02_ld_je_probe.csv")[, .(probe, single_cells, cd45_ihr_gate = cd45)]   # counts of MH_02 (Python)
M <- merge(E, P, by = "probe")
cat(sprintf("R: %d samples; CD45+ manual gate R = flag channel %d; R = Python %d; Single Cells R = Python %d (max |Δ| %d); sum CD45 R %d\n", nrow(M), sum(M$cd45_R == M$flag), sum(M$cd45_R == M$cd45_ihr_gate),
  sum(M$single_cells_R == M$single_cells), max(abs(M$single_cells_R - M$single_cells)), sum(M$cd45_R)))
fwrite(M, "MH_R01_zaehlung.csv")
fap_rows("samples", nrow(E), nrow(P), nrow(M)); fap_same("CD45 gate, relative", M$cd45_R / pmax(M$cd45_ihr_gate, 1), rep(1, nrow(M)), 0.002); fap_same("single cells, relative", M$single_cells_R / M$single_cells, rep(1, nrow(M)), 0.02)
fap_finish()
