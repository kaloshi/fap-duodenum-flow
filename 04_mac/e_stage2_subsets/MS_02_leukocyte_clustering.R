# MS_02 - clustering of leukocytes (reference runs):
# 25 type markers, arcsinh (stage-1 cofactors) -> scaling 1st-99th percentile -> cyCombine (batch = run, no covariate, 8x8, scale, seed 1234) -> FlowSOM 10x10 -> ConsensusClusterPlus, 20 metaclusters.
# Automatic containers per metacluster are written for orientation; the assignment used is the analyst decision in mac_metaclusters.yml.
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "..", "common", "fapcfg.R"))
suppressPackageStartupMessages({ library(data.table); library(FlowSOM); library(ConsensusClusterPlus); library(cyCombine); library(flowCore); library(dplyr) })
setwd(fap_stage("mac_stage2_reference")); SEED <- 1234L
D <- fap_parquet("MS_00_eingang.parquet")
TYP <- c("CD45", "BDCA2", "IgM", "CD16", "CD64", "CD206", "CD1c", "CD14", "HLA-DR", "CD24", "CD33", "CD138", "IgA", "CD123", "Lineage", "CD27", "CD163", "IgD", "CD11b", "CD11c", "CD1a", "CD19", "VSIG4", "CD68", "CD141")
mk <- make.names(TYP)   # names valid for cyCombine/tibble
skal <- function(x) { a <- quantile(x, .01); b <- quantile(x, .99); if (!is.finite(b - a) || b - a < 1e-12) rep(0, length(x)) else pmin(pmax((x - a) / (b - a), 0), 1) }
ZS <- as.data.table(setNames(lapply(TYP, function(m) skal(D[[paste0("as_", m)]])), mk))
df <- as_tibble(cbind(ZS, data.table(batch = as.character(D$run), sample = D$probe)))
set.seed(SEED); korr <- cyCombine::batch_correct(df, markers = mk, covar = NULL, xdim = 8, ydim = 8, seed = SEED, norm_method = "scale")
stopifnot(nrow(korr) == nrow(D))
M <- as.matrix(as.data.table(korr)[, ..mk])
set.seed(SEED); fs <- FlowSOM::ReadInput(flowFrame(M), transform = FALSE, scale = FALSE); fs <- FlowSOM::BuildSOM(fs, colsToUse = mk, xdim = 10, ydim = 10, silent = TRUE)
cc <- suppressMessages(ConsensusClusterPlus(t(fs$map$codes), maxK = 30, reps = 100, pItem = 0.9, pFeature = 1, clusterAlg = "hc", innerLinkage = "average", finalLinkage = "average", distance = "euclidean", seed = SEED, plot = NULL, verbose = FALSE))
knoten <- fs$map$mapping[, 1]; meta <- cc[[20]]$consensusClass[knoten]
cat("meta20 sizes:", paste(sort(table(meta), decreasing = TRUE), collapse = " "), "\n")
# containers for a grouping g
MYEL <- c("CD33", "CD11b", "CD14", "CD64", "CD68", "CD163", "CD206", "CD11c")
container <- function(g) { mk_c <- c("Lineage", "CD19", "IgM", "IgD", "IgA", "CD138", "HLA-DR", MYEL, "BDCA2", "CD123", "CD16")
  PZ <- D[, c(list(n = .N), lapply(setNames(mk_c, mk_c), function(m) 100 * mean(get(paste0("pos_", m))))), by = .(g = g)]
  PZ[, myel_max := do.call(pmax, .SD), .SDcols = MYEL]
  PZ[, container := fifelse(Lineage >= 50, "T/NK", fifelse(CD19 >= 50 | IgM >= 50 | IgD >= 50 | IgA >= 50, "B", fifelse(`HLA-DR` >= 50 & myel_max >= 50, "Myeloid",
    fifelse(CD138 >= 50, "Plasma", fifelse(BDCA2 >= 50 & CD123 >= 50, "pDC", "nicht zuordenbar")))))]
  PZ[, granulo_artig := container == "nicht zuordenbar" & `HLA-DR` < 50 & CD11b >= 50 & (CD16 >= 50 | CD33 >= 50)]; PZ }
zm <- D$`pos_HLA-DR` & Reduce(`|`, lapply(MYEL, function(m) D[[paste0("pos_", m)]])) & !D$pos_Lineage & !D$pos_CD19
zb <- D$pos_CD19 & !D$pos_Lineage
pruef <- function(PZ, g) { cn <- PZ$container[match(g, PZ$g)]; c(myel = mean(cn[zm] %in% c("Myeloid", "pDC")), b = mean(cn[zb] %in% c("B", "Plasma"))) }
PZ <- container(meta); a <- pruef(PZ, meta); ebene <- "meta20"
cat(sprintf("Absicherung meta20: Zellregel-myeloid im Myeloid-Container %.1f %% (n %d), Zellregel-B im B-Container %.1f %% (n %d)\n", 100 * a[["myel"]], sum(zm), 100 * a[["b"]], sum(zb)))
if (a[["myel"]] < .5 || a[["b"]] < .5) { PZ <- container(knoten); a2 <- pruef(PZ, knoten); ebene <- "SOM-Knoten"
  cat(sprintf("→ fallback to SOM nodes (100): myeloid %.1f %%, B %.1f %%\n", 100 * a2[["myel"]], 100 * a2[["b"]])) }
g <- if (ebene == "meta20") meta else knoten
print(PZ[, .(gruppen = .N, ereignisse = sum(n)), by = container])
fwrite(data.table(probe = D$probe, ev = D$ev, knoten = knoten, meta20 = meta, container_gruppe = paste0(ifelse(ebene == "meta20", "meta", "knoten"), g)), "MS_02_cluster.csv.gz")
PZ[, ebene := ebene]; fwrite(PZ, "MS_02_container.csv")
# mixture of runs per metacluster (batch diagnostics)
print(dcast(D[, .N, by = .(meta = meta, run)], meta ~ run, value.var = "N", fill = 0)[, lapply(.SD, function(x) x), by = meta])
cat("done, Ebene:", ebene, "\n")
