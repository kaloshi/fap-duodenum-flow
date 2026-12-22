# AN_R08 - independent check (R) of AN_08: sublineages assigned cell-wise by the same rules (container per node),
# heat-map medians and z-scores recalculated from the cells
suppressMessages({ library(flowCore); library(data.table) })
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R")); H <- fap_stage("nkt_analysis"); V <- FAP_DATA
setwd(fap_stage("nkt_analysis"))
CY <- fread(fap_ref("NKT_THRESHOLDS")); S5 <- setNames(CY$schwelle, CY$marker)
Z <- fread(file.path(H, "AN_03_zuordnung.csv.gz")); P <- fread(file.path(H, "AN_02_proben.csv")); PYS <- fread(file.path(H, "AN_08_zellen_sublinie.csv.gz"))
FOX <- c("FOXP3", "CXCR5", "CD223", "GranzymeB"); FOXP <- fap_artefact_samples()
A <- vector("list", nrow(P)); UMK <- c("CD127", "CD94", "CD4", "CRTH2", "NKp44", "CD56", "TCRgd", "CD3"); UT <- list()   # thresholds from unstained samples, determined in R
for (i in seq_len(nrow(P))) { p <- P[i]; zz <- Z[probe == p$probe]; E <- file.path(V, sprintf("NK_Run_%d_entmischt", p$run))
  X <- exprs(read.FCS(list.files(file.path(E, "FCS", "FINAL_K"), paste0("^", p$well, " "), full.names = TRUE), transformation = FALSE, truncate_max_range = FALSE))
  Xs <- X[zz$ev + 1L, , drop = FALSE]; A[[i]] <- asinh(Xs[, 8:41] / 6000)
  U <- exprs(read.FCS(list.files(file.path(E, "FCS_ungefaerbt_B", "FINAL_K"), paste0("^F", substr(p$well, 2, 3), " "), full.names = TRUE), transformation = FALSE, truncate_max_range = FALSE))
  fq <- quantile(Xs[, "FSC-A"], c(.025, .975), type = 7); sq <- quantile(Xs[, "SSC-A"], c(.025, .975), type = 7)
  U <- U[U[, "FSC-A"] >= fq[1] & U[, "FSC-A"] <= fq[2] & U[, "SSC-A"] >= sq[1] & U[, "SSC-A"] <= sq[2], , drop = FALSE]
  UT[[p$probe]] <- setNames(sapply(UMK, function(m) unname(quantile(asinh(U[, m] / 6000), .995, type = 7))), UMK) }
A <- do.call(rbind, A); stopifnot(nrow(A) == nrow(Z))
ps <- function(m) A[, m] > S5[[m]]; Tm <- Z$ebene == "T"; sauber <- !Z$probe %in% FOXP
kat <- ifelse(ps("TCRgd"), "gd T", ifelse(ps("CD4") & ps("CD8a"), "DP T", ifelse(ps("CD4"), "CD4", ifelse(ps("CD8a"), "CD8", "IEL-artige T (CD8dim/CD8-)"))))
kn <- data.table(node = Z$node[Tm], kat = kat[Tm])[, .N, by = .(node, kat)][order(node, -N)][, .SD[1], by = node]
cont <- rep("", nrow(Z)); cont[Tm] <- kn$kat[match(Z$node[Tm], kn$node)]
fein <- rep("", nrow(Z)); c4 <- cont == "CD4"; c8 <- cont == "CD8"
fein[c4 & sauber & ps("FOXP3") & !ps("CD127")] <- "Treg"
fein[c4 & fein == "" & ps("CD103") & ps("CD69")] <- "CD4 Trm CD103+"
fein[c4 & fein == "" & ps("CD45RA") & !ps("CD45RO")] <- "CD4 CD45RA+RO-"; fein[c4 & fein == ""] <- "CD4 Gedaechtnis"
fein[c8 & ps("CD103") & ps("CD69")] <- "CD8 Trm"; fein[c8 & fein == "" & ps("CD45RA") & !ps("CD45RO")] <- "CD8 CD45RA+RO-"
fein[c8 & fein == "" & ps("CD69")] <- "CD8 CD69+ CD103-"; fein[c8 & fein == ""] <- "CD8 CD69-"
dn <- cont == "IEL-artige T (CD8dim/CD8-)"; fein[dn & ps("TCRgd")] <- "gd T"; fein[dn & fein == ""] <- "IEL-artige T (CD8dim/CD8-)"
fein[cont == "gd T"] <- "gd T"; fein[cont == "DP T"] <- "DP T"
N <- !Tm; UTm <- do.call(rbind, UT); pu <- function(m) A[, m] > UTm[Z$probe, m]
# ILC strictly CD3-
nk <- N & pu("CD56") & pu("CD94") & !pu("TCRgd") & !pu("CD4"); fein[nk] <- "NK"; ilc <- N & !nk & pu("CD127") & !pu("CD94") & !pu("CD4") & !pu("CD3")
fein[ilc & pu("CRTH2")] <- "ILC2 (CRTH2+)"; fein[ilc & !pu("CRTH2") & pu("NKp44")] <- "ILC3 NKp44+"; fein[ilc & !pu("CRTH2") & !pu("NKp44")] <- "ILC NKp44- (ILC1/ILC3 NKp44-)"
fein[N & fein == ""] <- "nicht zuordenbar"
PT <- fread(file.path(H, "AN_08_schwellen_ungefaerbt.csv")); cat(sprintf("thresholds from unstained samples R vs Python: max |Δ| %.2e\n", max(abs(UTm[PT$probe, UMK] - as.matrix(PT[, ..UMK])))))
cat(sprintf("sublineage per cell equal to Python: %.4f %%; deviations %d\n", 100 * mean(fein == PYS$sublinie), sum(fein != PYS$sublinie)))
print(merge(data.table(sublinie = fein)[, .(R = .N), by = sublinie], PYS[, .(Py = .N), by = sublinie], by = "sublinie", all = TRUE))
# heat-map values
HW <- fread(file.path(H, "AN_08_heatmap_werte.csv")); mk <- unique(HW$marker); cl <- unique(HW$cluster)
M <- t(sapply(cl, function(k) sapply(mk, function(m) { w <- Z$meta == k; if (m %in% FOX) w <- w & sauber; median(A[w, m]) })))
S <- scale(M); R <- data.table(cluster = rep(cl, times = length(mk)), marker = rep(mk, each = length(cl)), median_R = as.vector(M), z_R = as.vector(S))
Q <- merge(R, HW, by = c("cluster", "marker"))
cat(sprintf("Heatmap: %d Werte; max |Δ Median| %.2e; max |Δ z| %.2e\n", nrow(Q), max(abs(Q$median_R - Q$median)), max(abs(Q$z_R - Q$z))))
# heat map B (per sublineage) recalculated from the cells
HB <- fread(file.path(H, "AN_08_heatmap_sublinien_werte.csv")); mk2 <- unique(HB$marker); su <- unique(HB$sublinie)
MB <- t(sapply(su, function(k) sapply(mk2, function(m) { w <- PYS$sublinie == k; if (m %in% FOX) w <- w & sauber; median(A[w, m]) })))
QB <- merge(data.table(sublinie = rep(su, times = length(mk2)), marker = rep(mk2, each = length(su)), median_R = as.vector(MB), z_R = as.vector(scale(MB))), HB, by = c("sublinie", "marker"))
cat(sprintf("Heatmap B: %d Werte; max |Δ Median| %.2e; max |Δ z| %.2e\n", nrow(QB), max(abs(QB$median_R - QB$median)), max(abs(QB$z_R - QB$z))))
fap_same("thresholds from unstained samples", UTm[PT$probe, UMK], as.matrix(PT[, ..UMK])); fap_rows("cells", length(fein), nrow(PYS)); fap_ok("sublineage of every cell", all(fein == PYS$sublinie))
fap_rows("heat map", nrow(R), nrow(HW), nrow(Q)); fap_same("heat map medians", Q$median_R, Q$median); fap_same("heat map z", Q$z_R, Q$z)
fap_rows("heat map B", nrow(HB), nrow(QB)); fap_same("heat map B medians", QB$median_R, QB$median); fap_same("heat map B z", QB$z_R, QB$z)
fap_finish()
