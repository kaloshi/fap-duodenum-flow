# MK_R04 - independent R recalculation of the suspicion patterns V1-V6 and V8 from events, R thresholds (MK_R03) and the Python cluster assignment.
# V7 (groups) is checked by MK_R03. Compared with MK_04_artefakt_verdacht.csv.
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R"))
suppressMessages({ library(data.table) })
setwd(fap_stage("mac_stage1_reference"))
MK <- c("Viability","CD45","BDCA2","IgM","CD16","CD64","CD206","CXCR3","CD1c","CD14","HLA-DR","CD24","CD33","CD138","IgA","CD123","Lineage","CD27",
        "CD163","IgD","CD11b","CD39","AR","CD11c","ER","CD1a","CD19","VSIG4","PD-L1","CD68","CD86","CD38","CD141")
AFS <- c("CD1c","CD206","AR","CD64","BDCA2","CD33","CD14"); NOVIA <- setdiff(MK, "Viability")
S <- as.matrix(read.csv(fap_ref("MAC_SPECTRA_V3"), row.names = 1, check.names = FALSE))[MK, ]
SP <- round(pmax(S / apply(S, 1, max), 0), 4); N <- SP / sqrt(rowSums(SP^2)); COS <- N %*% t(N)
E <- fap_parquet("MK_01_ereignisse.parquet")
QS <- fread("MK_R03_schwellen_vergleich.csv"); Q <- QS[, c("probe", paste0(MK, "_R"), "ssc_grenze_R", "via_klein_R", "via_gross_R"), with = FALSE]
setnames(Q, sub("_R$", "", names(Q))); Qm <- Q[match(E$probe, Q$probe)]
ls <- log10(pmax(E$`SSC-A`, 1)); OUT <- list(); LDR <- fread("MK_R03_ld.csv.gz"); stopifnot(all(LDR$ev == E$ev), all(LDR$probe == E$probe))
for (r in fap_runs("mac_reference")) { i <- which(E$run == r); X <- E[i]; q <- Qm[i]; l <- ls[i]
  cl <- fread(sprintf("MK_02_run%d_zuordnung.csv.gz", r))$cluster
  cf <- fread(sprintf("MK_02_run%d_kofaktoren.csv", r)); cf <- setNames(cf$kofaktor, cf$V1)
  T <- sapply(MK, function(m) asinh(X[[m]] / cf[[m]])); gm <- apply(T, 2, median); sdv <- apply(T, 2, sd)
  P <- sapply(MK, function(m) X[[m]] > q[[m]]); P[, "Viability"] <- LDR$ld_R[i]   # dead = manual gate LD (R/CytoML from MK_R03)
  ly <- X$cd45_flowjo & l <= q$ssc_grenze; fly <- median(X$`FSC-A`[ly])
  for (c0 in sort(unique(cl))) { m <- cl == c0; z <- (apply(T[m, , drop = FALSE], 2, median) - gm) / sdv; p <- colMeans(P[m, , drop = FALSE]); mp <- mean(p[NOVIA])
    v2 <- any(sapply(MK, function(a) z[[a]] >= 2 && sum(sapply(setdiff(MK, a), function(n) COS[a, n] >= .5 && z[[n]] <= -1)) >= 2))
    rat <- sapply(AFS, function(a) median(X[[a]][m] / q[[a]][m]))
    pr <- table(X$probe[m])
    OUT[[length(OUT) + 1]] <- data.table(run = r, cluster = c0, v1_R = mp >= .25 && median(X$`FSC-A`[m]) < .5 * fly, v2_R = v2,
      v3_R = sum(p[AFS] >= .5) >= 4 && p[["HLA-DR"]] < .5, v4_R = sum(rat < -1) >= 2, v5_R = p[["CD45"]] < .5 && mp >= .25,
      v6_R = max(pr) / sum(pr) >= .5, v8_R = p[["Viability"]] >= .3 && p[["Viability"]] < .5) } }
R <- rbindlist(OUT); P <- fread("MK_04_artefakt_verdacht.csv"); M <- merge(P, R, by = c("run", "cluster"))
M[klasse == "Plasmazelle", v5_R := FALSE]
for (v in c("v1", "v2", "v3", "v4", "v5", "v6", "v8")) cat(sprintf("%s: Python %d / R %d Cluster, equal %d/%d\n", v, sum(M[[v]]), sum(M[[paste0(v, "_R")]]), sum(M[[v]] == M[[paste0(v, "_R")]]), nrow(M)))
fwrite(M, "MK_R04_verdacht_vergleich.csv")
fap_rows("clusters", nrow(P), nrow(R), nrow(M)); for (v in c("v1", "v2", "v3", "v4", "v5", "v6", "v8")) fap_ok(paste("pattern", v, "equal in at least 98 % of clusters"), mean(M[[v]] == M[[paste0(v, "_R")]]) >= 0.98)
fap_finish()
