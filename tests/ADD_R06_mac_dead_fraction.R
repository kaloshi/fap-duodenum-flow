# ADD_R06 - independent R check of ADD_06 (fraction of dead events per MAC run). Tolerance 1e-9.
suppressMessages({ library(data.table) })
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R"))
L <- fap_stage("mac_stage1")
E <- fap_parquet(file.path(L, "MK_01_ereignisse.parquet"), c("probe", "run", "cd45_flowjo")); D <- fap_parquet(file.path(L, "MH_02_ld_ereignisse.parquet"))
stopifnot(nrow(D) == nrow(E), all(D$probe == E$probe)); E[, ld := as.logical(D$ld)]
E <- E[probe %in% fread(file.path(fap_stage("mac_stage2"), "MS_10_je_probe.csv"))$probe & !(probe %in% fread(file.path(fap_stage("mac_spigelman"), "MSP_01_excluded_samples.csv"))$probe)]
f <- function(e, b) merge(e[, .(pooled = 100 * mean(ld)), by = run], e[, .(a = 100 * mean(ld)), by = .(run, probe)][, .(med = median(a)), by = run], by = "run")[, basis := b]
R <- rbind(f(E, "alle Ereignisse"), f(E[cd45_flowjo == TRUE], "CD45-Gate")); P <- fread(file.path(fap_stage("additional"), "mac_dead_fraction", "ADD_06_dead_fraction.csv"))
m <- merge(R, P, by = c("basis", "run")); d <- max(abs(m$pooled - m$gepoolt_pct), abs(m$med - m$median_je_probe_pct)); ok <- nrow(m) == nrow(P) && d < 1e-9
cat(sprintf("rows %d, max |difference| %.2e: %s\n", nrow(m), d, if (ok) "ALL CHECKS PASSED" else "CHECK FAILED")); quit(status = if (ok) 0 else 1)
