# MK_R03 - independent R check of MK_01/MK_03.
# (1) thresholds: singlet gates with CytoML from the workspace on the unstained half B -> indices; values from WS_F1_K1220V (same events checked);
#     99.5th percentile per marker, SSC limit (own histogram function) and viability per SSC zone. Compared with MK_01_schwellen.csv.
# (2) classes and counts from the Python cluster assignment (MK_02) with own R thresholds; compared with MK_03.
# (3) suspicion groups (decision file mac_suspicion_groups.yml) with an own point-in-polygon test; compared per cluster.
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R"))
suppressMessages({ library(CytoML); library(flowWorkspace); library(flowCore); library(data.table) })
setwd(fap_stage("mac_stage1_reference"))
basis <- FAP_DATA; FS <- "WS_F1_K1220V"
MK <- c("Viability","CD45","BDCA2","IgM","CD16","CD64","CD206","CXCR3","CD1c","CD14","HLA-DR","CD24","CD33","CD138","IgA","CD123","Lineage","CD27",
        "CD163","IgD","CD11b","CD39","AR","CD11c","ER","CD1a","CD19","VSIG4","PD-L1","CD68","CD86","CD38","CD141")
lies <- function(f) exprs(read.FCS(f, transformation = FALSE, truncate_max_range = FALSE))
grenze <- function(ls) { v <- ls[ls > 4 & ls < 6.6]; br <- seq(min(v), max(v), length.out = 121); h <- hist(v, breaks = br, plot = FALSE, right = FALSE, include.lowest = TRUE)$counts
  h <- as.numeric(stats::filter(c(rep(0, 3), h, rep(0, 3)), rep(1/7, 7), sides = 2))[4:(length(h) + 3)]; m <- (br[-1] + br[-121]) / 2
  g <- which.max(ifelse(m >= 4.5 & m <= 5.8, h, -1)); s <- which(m > m[g] + 0.1 & m <= 6.2); min(m[s][which.min(h[s])], m[g] + 0.3) }
E <- fap_parquet("MK_01_ereignisse.parquet")
# ---------- (1) thresholds
wsp <- fap_ref("MAC_WSP_CD45")
TOP <- "/CD45 : BUV395 - Area, SSC - Area subset"; SING <- paste0(TOP, "/Singlets"); SC <- paste0(SING, "/Single Cells")
ws <- open_flowjo_xml(wsp); QR <- list()
for (r in fap_runs("mac_reference")) {
  g <- unique(grep(sprintf("^MAC Run %d .*gefärbt$", r), fj_ws_get_sample_groups(ws)$groupName, value = TRUE)); gg <- g[!grepl("ungefärbt", g)]; gu <- g[grepl("ungefärbt", g)]
  gs <- flowjo_to_gatingset(ws, name = gg, path = sprintf("%s/MAC_Run_%d_entmischt/FlowJo_GATE2/gefaerbt", basis, r), execute = FALSE)
  gu_s <- flowjo_to_gatingset(ws, name = gu, path = sprintf("%s/MAC_Run_%d_entmischt/FlowJo_GATE2/ungefaerbt_haelfteB", basis, r), execute = TRUE, emptyValue = FALSE, truncate_max_range = FALSE)
  for (sn in sampleNames(gs)) {
    gh <- gs[[sn]]; well <- substr(sn, 2, 3); pr <- sprintf("R%d_%s", r, substr(sn, 1, 3)); if (!(pr %in% E$probe)) next
    un <- grep(sprintf("^F%s ", well), sampleNames(gu_s), value = TRUE); stopifnot(length(un) == 1)
    gS <- gh_pop_get_gate(gh, SING); gC <- gh_pop_get_gate(gh, SC)
    fu <- gh_pop_get_data(gu_s[[un]], "root"); us <- as.logical(filter(fu, gS)@subSet) & as.logical(filter(fu, gC)@subSet)
    u0 <- exprs(cytoframe_to_flowFrame(gh_pop_get_data(gu_s[[un]], "root", inverse.transform = TRUE)))
    f1 <- Sys.glob(sprintf("%s/MAC_Run_%d_entmischt/FCS_ungefaerbt_B/%s/F%s *.fcs", basis, r, FS, well)); stopifnot(length(f1) == 1); U <- lies(f1)
    ok <- u0[, "SSC-A"] < 1e6; dd <- max(abs(U[ok, "SSC-A"] - u0[ok, "SSC-A"]) / pmax(abs(u0[ok, "SSC-A"]), 1)); if (dd >= 1e-4) cat("SSC-Abweichung", pr, dd, "\n"); stopifnot(nrow(U) == nrow(u0), dd < 1e-2)   # CytoML clips the inverse transformation above $PnR; raw data checked separately
    e <- E[probe == pr]; gz <- grenze(log10(pmax(e[cd45_flowjo == TRUE, `SSC-A`], 1))); lu <- log10(pmax(U[, "SSC-A"], 1))
    q <- sapply(MK, function(m) unname(quantile(U[us, m], .995)))
    QR[[pr]] <- data.table(probe = pr, t(q), n_B = sum(us), ssc_grenze = gz, via_klein = unname(quantile(U[us & lu <= gz, "Viability"], .995)), via_gross = unname(quantile(U[us & lu > gz, "Viability"], .995)))
  } }
QR <- rbindlist(QR); QP <- fread("MK_01_schwellen.csv"); M <- merge(QP, QR, by = "probe", suffixes = c("_py", "_R"))
rel <- function(a, b) max(abs(a - b) / pmax(abs(a), 1))
cat(sprintf("(1) thresholds: %d/%d samples; unstained singlets equal %d; SSC limit equal %d; max rel. deviation q99.5 Marker %.1e; Viability low %.1e, high %.1e\n",
  nrow(M), nrow(QP), sum(M$n_ungef_B_singlets == M$n_B), sum(abs(M$ssc_grenze_py - M$ssc_grenze_R) < 1e-9),
  max(sapply(MK, function(m) rel(M[[paste0(m, "_py")]], M[[paste0(m, "_R")]]))), rel(M$via_klein_py, M$via_klein_R), rel(M$via_gross_py, M$via_gross_R)))
# ---------- (3) groups
ART <- lapply(fap_decision("mac_suspicion_groups.yml")$groups, function(g) list(id = g$id, x = g$x, y = g$y, P = do.call(rbind, lapply(g$polygon_asinh, as.numeric)), kz = g$korrektur_beim_zeichnen))
impoly <- function(px, py, P) { n <- nrow(P); drin <- logical(length(px)); j <- n
  for (i in seq_len(n)) { xi <- P[i, 1]; yi <- P[i, 2]; xj <- P[j, 1]; yj <- P[j, 2]
    k <- ((yi > py) != (yj > py)) & (px < (xj - xi) * (py - yi) / (yj - yi) + xi); drin <- xor(drin, k); j <- i }; drin }
for (A in ART) E[, (paste0("R_", A$id)) := FALSE]
E[, R_lymph := FALSE]
for (pr in unique(E$probe)) { r <- as.integer(substr(pr, 2, 2)); w <- sub("^R[0-9]_", "", pr); i <- which(E$probe == pr)
  W <- lies(Sys.glob(sprintf("%s/MAC_Run_%d_entmischt/FCS/WS_F1/%s *.fcs", basis, r, w)))[E$ev[i] + 1L, , drop = FALSE]
  ly <- E$cd45_flowjo[i] & log10(pmax(E$`SSC-A`[i], 1)) <= QR[probe == pr, ssc_grenze]; set(E, i, "R_lymph", ly)
  for (A in ART) { x <- W[, A$x]; y <- W[, A$y]
    for (k in A$kz) { if (k$ziel == A$x) x <- x - k$k * W[, k$quelle]; if (k$ziel == A$y) y <- y - k$k * W[, k$quelle] }
    set(E, i, paste0("R_", A$id), ly & impoly(asinh(x / 6000), asinh(y / 6000), A$P)) } }
# ---------- (2) classes and counts
Qm <- QR[match(E$probe, QR$probe)]
POS <- as.data.table(lapply(setNames(MK, MK), function(m) E[[m]] > Qm[[m]]))
# dead = manual gate "LD", applied with CytoML to ALL events of the copies (independent of MH_02)
wl <- open_flowjo_xml(fap_ref("MAC_WSP_LD")); E[, ld_R := FALSE]
for (r in fap_runs("mac_reference")) { g <- unique(grep(sprintf("^MAC Run %d .* gefärbt$", r), fj_ws_get_sample_groups(wl)$groupName, value = TRUE))
  gs <- flowjo_to_gatingset(wl, name = g, path = sprintf("%s/MAC_Run_%d_entmischt/FlowJo_WS_F1_K1220V/gefaerbt", basis, r), execute = TRUE, emptyValue = FALSE, truncate_max_range = FALSE)
  for (sn in sampleNames(gs)) { pr <- sprintf("R%d_%s", r, substr(sn, 1, 3)); i <- which(E$probe == pr); if (!length(i)) next
    fr <- gh_pop_get_data(gs[[sn]], "root"); ld <- as.logical(filter(fr, gh_pop_get_gate(gs[[sn]], "/Singlets/Single Cells/CD45+ Ihr Gate/LD"))@subSet)
    set(E, i, "ld_R", ld[E$ev[i] + 1L]) } }
LDP <- fap_parquet("MH_02_ld_ereignisse.parquet"); cat(sprintf("(LD) events in LD: R %d | Python %d | equal %d/%d\n", sum(E$ld_R), sum(LDP$ld), sum(E$ld_R == LDP$ld), nrow(E)))
POS$Viability <- E$ld_R
NOVIA <- setdiff(MK, "Viability"); CL <- list(); PRr <- list(); GRr <- list()
for (r in fap_runs("mac_reference")) { i <- which(E$run == r); X <- E[i]; P <- POS[i]
  Z <- fread(sprintf("MK_02_run%d_zuordnung.csv.gz", r)); stopifnot(all(Z$ev == X$ev), all(Z$probe == X$probe)); cl <- Z$cluster
  cof <- fread(sprintf("MK_02_run%d_kofaktoren.csv", r)); cf <- setNames(cof$kofaktor, cof$V1)
  T <- as.data.table(lapply(setNames(MK, MK), function(m) asinh(X[[m]] / cf[[m]])))
  med <- T[, lapply(.SD, median), by = .(cl = cl)][order(cl)]; gm <- sapply(T, median); iqr <- sapply(T, function(v) diff(quantile(v, c(.25, .75)))); sdv <- sapply(T, sd)
  ps <- P[, lapply(.SD, mean), by = .(cl = cl)][order(cl)]; igaigm <- tapply(P$IgA | P$IgM, cl, mean)
  fsc10 <- quantile(X[cd45_flowjo == TRUE, `FSC-A`], .10); fscm <- tapply(X$`FSC-A`, cl, median)
  for (k in seq_len(nrow(med))) { c0 <- med$cl[k]; z <- (unlist(med[k, ..MK]) - gm) / sdv; p <- unlist(ps[k, ..MK]); mp <- mean(p[NOVIA])
    art <- sum(abs(unlist(med[k, ..MK]) - gm) > 10 * iqr) >= 3
    pcr <- z[["CD38"]] >= 1.5 && p[["CD38"]] >= .8 && p[["CD27"]] >= .5 && igaigm[[as.character(c0)]] >= .5 && p[["CD138"]] >= .3 && z[["CD24"]] <= 0 && p[["Viability"]] < .5
    kl <- if (pcr) "Plasmazelle" else if (art) "Artefakt" else if (p[["Viability"]] >= .5) "tot" else if (p[["CD45"]] >= .5) "Leukozyt" else
      if (mp < .05 && fscm[[as.character(c0)]] < fsc10) "Trümmer" else if (p[["CD24"]] >= .3 || p[["CD138"]] >= .3 || mp >= .10) "Epithel/Parenchym" else "CD45⁻ ohne Zuordnung"
    CL[[length(CL) + 1]] <- data.table(run = r, cluster = c0, klasse_R = kl, n_roh_R = sum(cl == c0)) }
  kmap <- rbindlist(CL)[run == r]; kl <- kmap$klasse_R[match(cl, kmap$cluster)]
  leuko <- (kl == "Leukozyt" & P$CD45) | kl == "Plasmazelle"
  D <- data.table(probe = X$probe, inn = X$cd45_flowjo, leuko = leuko, w = X$gewicht)
  PRr[[r]] <- D[, .(flowjo_cd45_R = sum(inn), cluster_leukozyten_R = sum(w * leuko), im_gate_verworfen_R = sum(!leuko & inn)), by = probe]
  for (A in ART) GRr[[length(GRr) + 1]] <- data.table(run = r, cluster = cl, g = A$id, m = X[[paste0("R_", A$id)]])[, .(n_R = sum(m)), by = .(run, cluster, g)] }
CLr <- rbindlist(CL); CP <- fread("MK_03_cluster.csv"); M2 <- merge(CP[, .(run, cluster, klasse, n_roh)], CLr, by = c("run", "cluster"))
cat(sprintf("(2) classes: %d/%d Cluster equal (n equal %d)\n", sum(M2$klasse == M2$klasse_R), nrow(CP), sum(M2$n_roh == M2$n_roh_R)))
if (any(M2$klasse != M2$klasse_R)) print(M2[klasse != klasse_R])
PP <- merge(fread("MK_03_je_probe.csv"), rbindlist(PRr), by = "probe")
cat(sprintf("    counts: %d samples; manual CD45 equal %d; cluster leukocytes max rel. deviation %.1e; discarded within the gate equal %d\n", nrow(PP), sum(PP$flowjo_cd45 == PP$flowjo_cd45_R),
  rel(PP$cluster_leukozyten, PP$cluster_leukozyten_R), sum(PP$im_gate_verworfen == PP$im_gate_verworfen_R)))
GRr <- rbindlist(GRr); G2 <- melt(CP[, c("run", "cluster", paste0(sapply(ART, `[[`, "id"), "_n")), with = FALSE], id.vars = c("run", "cluster"), variable.name = "g", value.name = "n_py")
G2[, g := sub("_n$", "", g)]; G2 <- merge(G2, GRr, by = c("run", "cluster", "g"))
cat(sprintf("(3) groups per cluster: %d/%d rows equal; sums Py %s | R %s\n", sum(G2$n_py == G2$n_R), nrow(G2),
  paste(G2[, sum(n_py), by = g][, paste(g, V1)], collapse = " "), paste(G2[, sum(n_R), by = g][, paste(g, V1)], collapse = " ")))
fwrite(M, "MK_R03_schwellen_vergleich.csv"); fwrite(M2, "MK_R03_klassen_vergleich.csv"); fwrite(PP, "MK_R03_zaehlung_vergleich.csv"); fwrite(G2, "MK_R03_gruppen_vergleich.csv")
fwrite(E[, .(probe, ev, ld_R)], "MK_R03_ld.csv.gz")   # for MK_R04
# gates are read by a second program (CytoML) and the thresholds come from few events above the 99.5th percentile: agreement is not exact (docs/PIPELINE.md, checks)
fap_rows("samples", nrow(QP), nrow(M)); fap_ok("thresholds within 20 %", max(sapply(c(MK), function(m) rel(M[[paste0(m, "_py")]], M[[paste0(m, "_R")]]))) <= 0.2)
fap_ok("unstained singlets within 1 %", max(abs(M$n_ungef_B_singlets - M$n_B) / M$n_ungef_B_singlets) <= 0.01); fap_ok("dead-cell gate: at least 99.5 % of events equal", mean(E$ld_R == LDP$ld) >= 0.995)
fap_rows("clusters", nrow(CP), nrow(M2)); fap_ok("cluster class equal in at least 98 %", mean(M2$klasse == M2$klasse_R) >= 0.98); fap_ok("cluster sizes", all(M2$n_roh == M2$n_roh_R))
fap_ok("leukocytes per sample: median difference at most 1 %", median(abs(PP$cluster_leukozyten - PP$cluster_leukozyten_R) / pmax(PP$cluster_leukozyten, 1)) <= 0.01); fap_ok("suspicion groups equal in at least 99 % of rows", mean(G2$n_py == G2$n_R) >= 0.99)
fap_finish()
