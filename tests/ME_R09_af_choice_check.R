# ME_R09 - independent R check of ME_09: metrics on the learning run (rSD of unstained, separation index, T-cell median), choice per marker, criteria K1-K4 for WS and WS_F1 on the other runs.
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R"))
setwd(fap_stage("mac_unmixing"))
suppressMessages({ library(flowCore); library(data.table) })
V <- FAP_DATA; A <- fap_stage("mac_unmixing")
MK <- c("Viability","CD45","BDCA2","IgM","CD16","CD64","CD206","CXCR3","CD1c","CD14","HLA-DR","CD24","CD33","CD138","IgA","CD123","Lineage","CD27",
        "CD163","IgD","CD11b","CD39","AR","CD11c","ER","CD1a","CD19","VSIG4","PD-L1","CD68","CD86","CD38","CD141")
TPOS <- c("Lineage","CD45","CD27","CD38","HLA-DR","CXCR3","CD39","PD-L1","CD16","CD11b","CD24","Viability")
K3 <- c("CD19","IgD","IgM","IgA","CD27","CD24","CD38","CD138","CD64","CD14","CD68","CD163","CD206")
E <- fap_parquet(file.path(fap_stage("mac_cd45"), "MC_01_ereignisse.parquet"), c("probe","ev","cd45_flowjo","run"))[cd45_flowjo == TRUE & run %in% fap_runs("mac_reference")]; LEARN <- as.integer(fap_cohort()$runs$mac_af_learning)
lies <- function(f) exprs(read.FCS(f, transformation = FALSE, truncate_max_range = FALSE))
rsd <- function(v) 1.4826 * median(abs(v - median(v)))
grenze <- function(ls) { v <- ls[ls > 4 & ls < 6.6]; br <- seq(min(v), max(v), length.out = 121); h <- hist(v, breaks = br, plot = FALSE, right = FALSE, include.lowest = TRUE)$counts
  h <- as.numeric(stats::filter(c(rep(0, 3), h, rep(0, 3)), rep(1/7, 7), sides = 2))[4:(length(h) + 3)]; m <- (br[-1] + br[-121]) / 2
  g <- which.max(ifelse(m >= 4.5 & m <= 5.8, h, -1)); s <- which(m > m[g] + 0.1 & m <= 6.2); min(m[s][which.min(h[s])], m[g] + 0.3) }
basis <- function(r, w, ev) {
  D <- lapply(c(WS = "WS", WS_AF = "WS_AF"), function(f) { a <- Sys.glob(file.path(V, sprintf("MAC_Run_%d_entmischt/FCS/%s/%s *.fcs", r, f, w))); b <- Sys.glob(file.path(V, sprintf("MAC_Run_%d_entmischt/FCS_ungefaerbt_B/%s/F%s *.fcs", r, f, substr(w, 2, 3))))
    if (length(a) != 1 || length(b) != 1) return(NULL); list(X = lies(a), U = lies(b)) })
  if (any(sapply(D, is.null)) || length(ev) < 50) return(NULL)
  X0 <- D$WS$X; U0 <- D$WS$U; ls <- log10(pmax(X0[ev, "SSC-A"], 1)); lym <- ev[ls <= grenze(ls)]
  ub <- rep(TRUE, nrow(U0)); for (cc in c("FSC-A", "SSC-A")) { q <- quantile(X0[ev, cc], c(.01, .99)); ub <- ub & U0[, cc] >= q[1] & U0[, cc] <= q[2] }
  q <- sapply(MK, function(m) unname(quantile(U0[ub, m], .995))); Tz <- lym[X0[lym, "Lineage"] > q[["Lineage"]] & !(X0[lym, "CD19"] > q[["CD19"]])]
  list(D = D, ev = ev, lym = lym, ub = ub, T = Tz) }
KZ <- list(); B2 <- list()
for (pr in unique(E[run == LEARN, probe])) { B <- basis(LEARN, sub("^R[0-9]_", "", pr), E[probe == pr, ev] + 1L); if (is.null(B)) next; B2[[pr]] <- B
  for (f in names(B$D)) { X <- B$D[[f]]$X; Uu <- B$D[[f]]$U[B$ub, , drop = FALSE]
    for (m in MK) { sd <- max(rsd(Uu[, m]), 1e-9); mu <- median(Uu[, m]); v <- sort(X[B$ev, m]); top <- v[(floor(0.95 * length(v)) + 1):length(v)]
      KZ[[length(KZ) + 1]] <- data.table(probe = pr, fassung = f, marker = m, rsd = sd, si = (median(top) - mu) / (2 * sd), tmed = if (length(B$T) >= 20) median(asinh(X[B$T, m] / (5 * sd))) else NA_real_) } } }
KZ <- rbindlist(KZ); M <- dcast(KZ[, .(rsd = median(rsd), si = median(si), tmed = median(tmed, na.rm = TRUE)), by = .(marker, fassung)], marker ~ fassung, value.var = c("rsd", "si", "tmed"))
M[, wahl_R := fifelse(marker == "Viability", "WS", fifelse(rsd_WS_AF <= 0.8 * rsd_WS & si_WS_AF >= 0.5 * si_WS & (marker %in% TPOS | tmed_WS_AF <= tmed_WS + 0.1), "WS_AF", "WS"))]
P <- fread(file.path(A, "ME_09_af_wahl.csv")); setnames(P, 1, "marker"); W <- merge(P[, .(marker, wahl)], M[, .(marker, wahl_R)], by = "marker")
cat(sprintf("AF-Wahl: %d Marker, %d abweichend; WS_AF in R: %s\n", nrow(W), sum(W$wahl != W$wahl_R), paste(M[wahl_R == "WS_AF", marker], collapse = ", ")))
wahl <- setNames(M$wahl_R, M$marker)
krit <- function(X, U, B) { Uu <- U[B$ub, , drop = FALSE]; q <- sapply(MK, function(m) unname(quantile(Uu[, m], .995))); sd <- sapply(MK, function(m) max(rsd(Uu[, m]), 1e-9))
  Xl <- X[B$lym, , drop = FALSE]; if (nrow(Xl) < 50) return(NULL); pos <- sapply(MK, function(m) Xl[, m] > q[[m]]); cd19 <- pos[, "CD19"]; igd <- pos[, "IgD"]; t <- pos[, "Lineage"] & !cd19
  z <- data.table(k1 = 100 * mean(cd19), k2 = 100 * sum(igd & !cd19) / max(sum(igd), 1), k4 = 100 * mean(pos[, "CD68"]))
  for (m in K3) z[[paste0("k3_", m)]] <- if (sum(t) >= 20) median(asinh(Xl[t, m] / (5 * sd[[m]]))) else NA_real_; z }
Z <- list()
for (pr in unique(E[run != LEARN, probe])) { r <- as.integer(substr(pr, 2, 2)); B <- basis(r, sub("^R[0-9]_", "", pr), E[probe == pr, ev] + 1L); if (is.null(B)) next
  X1 <- B$D$WS$X; U1 <- B$D$WS$U; for (m in MK) if (wahl[[m]] == "WS_AF") { X1[, m] <- B$D$WS_AF$X[, m]; U1[, m] <- B$D$WS_AF$U[, m] }
  for (nm in c("WS", "WS_F1")) { z <- if (nm == "WS") krit(B$D$WS$X, B$D$WS$U, B) else krit(X1, U1, B); if (!is.null(z)) Z[[length(Z) + 1]] <- cbind(data.table(fassung = nm, run = r, probe = pr), z) } }
Z <- rbindlist(Z); R <- Z[, lapply(.SD, median, na.rm = TRUE), by = .(fassung, run), .SDcols = -c("probe")]
for (nm in unique(R$fassung)) { d <- R[fassung == nm]; k3 <- sapply(K3, function(m) sum(abs(d[[paste0("k3_", m)]]) < .5, na.rm = TRUE))
  cat(sprintf("%s: K1 Median %.2f | K2 Median %.1f | K3 Marker %d | K4 Median %.1f\n", nm, median(d$k1), median(d$k2), sum(k3 >= 4), median(d$k4))) }
fwrite(Z, file.path(A, "ME_R09_kriterien_nutzergate.csv")); fwrite(M, file.path(A, "ME_R09_af_wahl.csv"))
fap_rows("markers", length(MK), nrow(P), nrow(W)); fap_ok("choice of every marker", all(W$wahl == W$wahl_R))
fap_finish()
