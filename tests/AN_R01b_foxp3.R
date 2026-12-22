# AN_R01b - independent R check of AN_01b: read FCS with flowCore, analysis cells from AN_01_zuordnung, count FOXP3+ among CD3+, compare the lists.
suppressMessages({ library(flowCore); library(reticulate); library(data.table) })
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R")); H <- fap_stage("nkt_analysis"); V <- FAP_DATA; np <- import("numpy")
setwd(fap_stage("nkt_analysis"))
CY <- fread(fap_ref("NKT_THRESHOLDS")); cy <- setNames(CY$schwelle, CY$marker)
P <- fread(file.path(H, "AN_01_proben.csv"), colClasses = list(character = c("spender")))
erg <- rbindlist(lapply(seq_len(nrow(P)), function(i) { p <- P[i]
  z <- np$load(file.path(H, "AN_01_zuordnung", paste0(p$probe, ".npy"))); ev <- as.integer(z[, 1]) + 1L
  f <- Sys.glob(file.path(V, sprintf("NK_Run_%d_entmischt", p$run), "FCS", "FINAL_K", paste0(p$well, " *.fcs")))[1]
  ff <- read.FCS(f, transformation = FALSE, truncate_max_range = FALSE, emptyValue = FALSE); X <- exprs(ff)[ev, , drop = FALSE]
  nm <- pData(parameters(ff))$name; colnames(X) <- nm; A <- asinh(X / 6000); T <- A[, "CD3"] > cy["CD3"]
  data.table(probe = p$probe, n = nrow(X), foxp3_T = 100 * mean(A[T, "FOXP3"] > cy["FOXP3"]), cxcr5_T = 100 * mean(A[T, "CXCR5"] > cy["CXCR5"]),
             cd223_T = 100 * mean(A[T, "CD223"] > cy["CD223"])) }))
Py <- fread(file.path(H, "AN_01b_foxp3_je_probe.csv")); m <- merge(erg, Py[, .(probe, n_py = n, foxp3_py = `FOXP3_T%`)], by = "probe")
liste_r <- sort(m[foxp3_T > 50 & (cxcr5_T > 5 * median(cxcr5_T) | cd223_T > 5 * median(cd223_T)) & n >= 300, probe]); liste_py <- readLines(file.path(H, "AN_01b_foxp3_proben.txt")); liste_py <- liste_py[nzchar(liste_py)]
cat(sprintf("samples %d, n equal %d, max |ΔFOXP3_T%%| %.2e\nR list: %s\nPython list: %s\nequal: %s\n", nrow(m), sum(m$n == m$n_py), max(abs(m$foxp3_T - m$foxp3_py)),
            paste(liste_r, collapse = ", "), paste(liste_py, collapse = ", "), identical(liste_r, sort(liste_py))))
fap_rows("samples", nrow(P), nrow(Py), nrow(m)); fap_same("cells", m$n, m$n_py, 0); fap_same("FOXP3+ % of T cells", m$foxp3_T, m$foxp3_py)
fap_ok("list of artefact samples", identical(liste_r, sort(liste_py)))
fap_finish()
