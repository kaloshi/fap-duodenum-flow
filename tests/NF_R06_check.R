# NF_R06 - R check of NF_06 (CD4+ among B-like cells) from FCS, flowCore.
suppressMessages({ library(flowCore); library(data.table); library(reticulate) })
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R")); H <- fap_stage("nkt_final"); V <- FAP_DATA; np <- import("numpy")
setwd(fap_stage("nkt_final"))
CY <- fread(fap_ref("NKT_THRESHOLDS")); S5 <- setNames(CY$schwelle, CY$marker)
P <- fread(file.path(fap_stage("nkt_analysis"), "AN_02_proben.csv"), colClasses = list(character = "spender")); P <- P[!(fap_pad(spender) %in% fap_excluded_donors())]; G <- fap_stage("nkt_gating"); GZ <- fread(file.path(G, "GS_01_zahlen.csv"))
lies <- function(f) { fc <- read.FCS(f, transformation = FALSE, truncate_max_range = FALSE); x <- exprs(fc); colnames(x) <- pData(parameters(fc))$name; x }
R <- rbindlist(lapply(seq_len(nrow(P)), function(i) { p <- P[i]
  g <- GZ[startsWith(gruppe, sprintf("Run %d", p$run)) & grepl(" gefärbt", gruppe) & startsWith(datei, p$well)][1]
  ms <- np$load(file.path(G, "GS_01_mitglied", paste0(gsub("(*UCP)[^\\w.-]+", "_", g$gruppe, perl = TRUE), "__", g$datei, ".npy")))
  ca <- np$load(file.path(fap_stage("nkt_artefacts"), "CL_01_mitglied", sprintf("Run%d_%s.npy", p$run, p$well))); art <- rep(FALSE, length(ms)); art[as.integer(ca[ca[, 3] == 1, 1]) + 1L] <- TRUE
  X <- lies(list.files(file.path(V, sprintf("NK_Run_%d_entmischt", p$run), "FCS", "FINAL_K"), paste0("^", p$well, " "), full.names = TRUE))[as.logical(ms) & !art, ]
  Z <- asinh(X / 6000); b <- Z[, "Lineage"] > 1 & Z[, "HLA-DR"] > S5[["HLA-DR"]] & !(Z[, "CD3"] > S5[["CD3"]])
  data.table(probe = p$probe, n_b = sum(b), cd4 = if (sum(b)) 100 * mean(Z[b, "CD4"] > S5[["CD4"]]) else NA_real_) }))
Py <- fread(file.path(H, "NF_06_b_aehnlich_cd4.csv")); m <- merge(R, Py, by = "probe")
cat(sprintf("NF_06: %d samples, n_b equal %d, max |Δ CD4+%%| %.1e\n", nrow(m), sum(m$n_b.x == m$n_b.y), max(abs(m$cd4 - m$cd4pos_pct_b), na.rm = TRUE)))
stopifnot(all(m$n_b.x == m$n_b.y), max(abs(m$cd4 - m$cd4pos_pct_b), na.rm = TRUE) < 1e-9); cat("CHECK PASSED\n")
