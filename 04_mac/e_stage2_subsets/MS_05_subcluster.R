# MS_05 - sub-clustering of the B and myeloid compartments (FlowSOM 8x8 for B, 6x6 for myeloid; ConsensusClusterPlus, k = 22, seed 1234),
# compartments from the analyst assignment (MS_00c), uncorrected arcsinh values, scaling 1st-99th percentile. Labels: MS_06.
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "..", "common", "fapcfg.R"))
suppressPackageStartupMessages({ library(data.table); library(FlowSOM); library(ConsensusClusterPlus); library(cluster); library(flowCore) })
setwd(fap_stage("mac_stage2_reference")); SEED <- 1234L
D <- fap_parquet("MS_00c_eingang.parquet")
MK_B <- c("CD19", "CD24", "CD27", "CD38", "IgM", "IgD", "IgA", "CD138", "HLA-DR", "CD11c", "CXCR3", "PD-L1")
MK_M <- c("CD14", "CD16", "CD11b", "CD11c", "CD33", "CD64", "CD68", "CD163", "CD206", "VSIG4", "CD1c", "CD1a", "CD141", "BDCA2", "CD123", "HLA-DR", "CD86")
sub <- function(idx, marker, name, xdim, ydim) {
  M <- sapply(marker, function(m) { v <- D[[paste0("as_", m)]][idx]; q <- quantile(v, c(.01, .99)); if (diff(q) <= 0) rep(0, length(v)) else pmin(pmax((v - q[1]) / diff(q), 0), 1) })
  set.seed(SEED); fs <- FlowSOM::ReadInput(flowFrame(M), transform = FALSE, scale = FALSE); fs <- FlowSOM::BuildSOM(fs, colsToUse = seq_along(marker), xdim = xdim, ydim = ydim, silent = TRUE)
  cc <- suppressMessages(ConsensusClusterPlus(t(fs$map$codes), maxK = 22, reps = 100, pItem = 0.9, pFeature = 1, clusterAlg = "hc", distance = "euclidean", seed = SEED, plot = NULL, verbose = FALSE))
  cl <- cc[[22]]$consensusClass[fs$map$mapping[, 1]]; cat(sprintf("%s: %d cells, %d fine clusters\n", name, length(idx), length(unique(cl)))); cl }
iB <- which(D$komp == "B"); iM <- which(D$komp == "Myeloid")
D[, fein := NA_character_]; D[iB, fein := paste0("B", sub(iB, MK_B, "B-Kompartiment", 8, 8))]; D[iM, fein := paste0("M", sub(iM, MK_M, "Myeloid-Kompartiment", 6, 6))]
fwrite(D[, .(probe, ev, run, komp, gruppe_nutzer, meta20, fein)], "MS_05_fein.csv.gz"); cat("done\n")
