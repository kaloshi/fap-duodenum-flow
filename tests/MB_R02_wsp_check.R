# MB_R02 - independent check of the MAC workspace (MB_02) with CytoML/flowWorkspace: event counts per sample and gate against the Python counts (_gates.csv).
# Criterion: difference <= 0.1 % of the gate per sample (events on the edge).
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R"))
setwd(fap_stage("mac_base"))
suppressMessages({ library(CytoML); library(flowWorkspace); library(data.table) })
wsp <- commandArgs(TRUE)[1]
# per group (run x stained/unstained) with its own path, because equal file names exist in several version folders
ws <- open_flowjo_xml(wsp)
x <- xml2::read_xml(wsp); uris <- xml2::xml_attr(xml2::xml_find_all(x, "//SampleList/Sample/DataSet"), "uri")
ordner <- fap_fcs_dir(uris)
gr <- setdiff(fj_ws_get_sample_groups(ws)$groupName, "All Samples")
st <- rbindlist(lapply(unique(gr), function(g) {
  pf <- ordner[grepl(if (grepl("ungefärbt$", g)) "ungefaerbt_haelfteB$" else "/gefaerbt$", ordner) & grepl(sprintf("MAC_Run_%s_entmischt", sub("^MAC Run ([0-9]).*$", "\\1", g)), ordner)]
  stopifnot(length(pf) == 1)
  gs <- flowjo_to_gatingset(ws, name = g, path = pf, execute = TRUE, emptyValue = FALSE, truncate_max_range = FALSE)
  as.data.table(gs_pop_get_stats(gs, type = "count")) }))
st[, datei := sub("_[0-9]+$", "", sample)]
p <- c(Zellen = "/Zellen", Singlets = "/Zellen/Singlets", Leukozyten_CD45 = "/Zellen/Singlets/Leukozyten CD45+",
       Lebend = "/Zellen/Singlets/Leukozyten CD45+/Lebend", Leukozyten_FSC_SSC = "/Zellen/Singlets/Leukozyten CD45+/Lebend/Leukozyten FSC-SSC",
       Lymphozyten = "/Zellen/Singlets/Leukozyten CD45+/Lebend/Leukozyten FSC-SSC/Lymphozyten")
p <- p[p %in% st$pop]   # workspaces built with --bis-cd45 contain only cells/singlets/CD45+
R <- dcast(st[pop %in% p][, gate := names(p)[match(pop, p)]], datei ~ gate, value.var = "count")
P <- fread(sub("\\.wsp$", "_gates.csv", wsp))
cat(sprintf("samples R %d, Python %d\n", nrow(R), nrow(P)))
schlecht <- 0
for (k in names(p)) {
  m <- merge(R[, .(datei, r = get(k))], P[!is.na(get(k)), .(datei, py = get(k))], by = "datei")
  tol <- pmax(1, ceiling(0.001 * m$py)); ab <- sum(abs(m$r - m$py) > tol); schlecht <- schlecht + ab
  cat(sprintf("%-20s samples %3d | Σ|Δ| %6d | max|Δ| %4d | above tolerance %d\n", k, nrow(m), sum(abs(m$r - m$py)), max(abs(m$r - m$py)), ab))
}
fwrite(R, sub("\\.wsp$", "_zaehlung_R.csv", wsp))
fap_rows("samples", nrow(R), nrow(P)); fap_ok("gate counts within 0.1 % per sample", schlecht == 0)
fap_finish()
