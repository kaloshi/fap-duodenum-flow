# MC_R00 - counts of all gates in the workspace adjusted by hand, per group with its own path.
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R"))
setwd(fap_stage("mac_cd45"))
suppressMessages({ library(CytoML); library(flowWorkspace); library(data.table) })
wsp <- commandArgs(TRUE)[1]; aus <- commandArgs(TRUE)[2]
ws <- open_flowjo_xml(wsp)
x <- xml2::read_xml(wsp); uris <- xml2::xml_attr(xml2::xml_find_all(x, "//SampleList/Sample/DataSet"), "uri")
ordner <- fap_fcs_dir(uris)
gr <- setdiff(fj_ws_get_sample_groups(ws)$groupName, c("All Samples", "Compensation"))
st <- rbindlist(lapply(unique(gr), function(g) {
  pf <- ordner[grepl(if (grepl("ungefärbt$", g)) "ungefaerbt_haelfteB$" else "/gefaerbt$", ordner) & grepl(sprintf("MAC_Run_%s_entmischt", sub("^MAC Run ([0-9]).*$", "\\1", g)), ordner)]
  stopifnot(length(pf) == 1)
  gs <- flowjo_to_gatingset(ws, name = g, path = pf, execute = TRUE, emptyValue = FALSE, truncate_max_range = FALSE)
  d <- as.data.table(gs_pop_get_stats(gs, type = "count")); d[, gruppe := g]; d[, ordner := pf]; d }))
st[, datei := sub("_[0-9]+$", "", sample)]
fwrite(st, aus)
print(st[, .(proben = .N, summe = sum(count), median = median(count)), by = .(gef = !grepl("ungef", gruppe), pop)])
PY <- fread(file.path(fap_stage("mac_cd45"), "MC_01_zaehlung_python.csv")); L <- st[basename(pop) == "Leukozyten CD45+", .(run = as.integer(sub("^MAC Run ([0-9]).*$", "\\1", gruppe)), datei, n_R = count)]
m <- merge(L, PY[, .(run, datei, cd45_flowjo)], by = c("run", "datei")); fap_rows("stained samples", nrow(PY), nrow(m)); fap_same("CD45 gate, relative", m$n_R / pmax(m$cd45_flowjo, 1), rep(1, nrow(m)), 0.01)
fap_finish()
