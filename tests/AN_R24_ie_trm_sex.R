# AN_R24 - independent check of AN_24: sex read from the local sources (donor code and sex only), CD8 Trm cells from FCS (flowCore),
# thresholds per run and marker with mclust (2 components, unequal variances) = posterior 0.5 between the means; IE-TRM fractions and Mann-Whitney recalculated.
suppressMessages({ library(flowCore); library(data.table); library(readxl); library(mclust) })
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R")); H <- fap_stage("nkt_analysis"); V <- FAP_DATA
setwd(fap_stage("nkt_analysis"))
MK <- c("CD94", "CD39", "CD103")
# sex from the local sources (config/clinical_sources.yml)
quelle <- function(q) { s <- as.data.table(read_excel(q$path, sheet = if (is.null(q$sheet)) 1 else q$sheet, col_types = "text", .name_repair = "minimal"))
  s <- if (is.character(q$columns)) s[, unlist(q$columns), with = FALSE] else s[, as.integer(unlist(q$columns)) + 1L, with = FALSE]
  setnames(s, c("Patient_ID", "Sex")); s[, Sex := trimws(Sex)]; s }
QL <- lapply(fap_clinical_sources()$sex_sources, quelle); while (length(QL) < 3) QL[[length(QL) + 1]] <- data.table(Patient_ID = character(), Sex = character())
s1 <- QL[[1]]; s2 <- QL[[2]]; s3 <- QL[[3]]
je <- function(s) { s <- s[Sex %in% c("0", "1") & !is.na(Patient_ID)]; s[, Patient_ID := formatC(as.integer(trimws(Patient_ID)), width = 4, flag = "0")]
  s[, .(sex = if (uniqueN(Sex) == 1) Sex[1] else "x"), by = Patient_ID] }
G <- merge(merge(je(s1), je(s2), by = "Patient_ID", all = TRUE, suffixes = c("_1", "_2")), je(s3)[, .(Patient_ID, sex_3 = sex)], by = "Patient_ID", all = TRUE)
P <- fread(file.path(H, "AN_01_proben.csv"), colClasses = list(character = "spender"))[n_analyse >= 300]; P[, spender := formatC(as.integer(spender), width = 4, flag = "0")]
Z <- fread(file.path(H, "AN_08_zellen_sublinie.csv.gz"))
L <- rbindlist(lapply(seq_len(nrow(P)), function(i) { p <- P[i]; z <- Z[probe == p$probe]
  f <- Sys.glob(file.path(V, sprintf("NK_Run_%d_entmischt", p$run), "FCS", "FINAL_K", paste0(p$well, " *.fcs")))[1]
  X <- exprs(read.FCS(f, transformation = FALSE, truncate_max_range = FALSE, emptyValue = FALSE))[z$ev + 1L, MK, drop = FALSE]
  data.table(probe = p$probe, run = p$run, sublinie = z$sublinie, ebene = z$ebene, asinh(X / 6000)) }))
TRM <- L[sublinie == "CD8 Trm"]
schwelle <- function(x) { m <- Mclust(x, G = 2, modelNames = "V", verbose = FALSE); mu <- m$parameters$mean; hi <- which.max(mu)
  grid <- seq(min(mu), max(mu), length.out = 2001); po <- predict(m, grid)$z[, hi]; grid[which.min(abs(po - 0.5))] }
SW <- TRM[, c(list(n = .N), lapply(.SD, schwelle)), by = run, .SDcols = MK][order(run)]
TRM <- merge(TRM, SW[, .(run, t94 = CD94, t39 = CD39, t103 = CD103)], by = "run")
TRM[, ie := CD94 > t94 & CD39 > t39 & CD103 > t103]
R <- merge(TRM[, .(n_trm = .N, n_ie = sum(ie)), by = probe], L[ebene == "T", .(n_T = .N), by = probe], by = "probe")
R[, ie_pct_trm := fifelse(n_trm >= 30, 100 * n_ie / n_trm, NA_real_)]
R <- merge(R, P[, .(probe, spender, ad)], by = "probe"); R <- merge(R, G, by.x = "spender", by.y = "Patient_ID", all.x = TRUE)
R[, sex := fifelse((!is.na(sex_1) & !is.na(sex_2) & sex_1 != sex_2) | (!is.na(sex_3) & !is.na(fcoalesce(sex_1, sex_2)) & sex_3 != fcoalesce(sex_1, sex_2)), "Konflikt",
                  fifelse(fcoalesce(sex_1, sex_2, sex_3) == "0", "w", "m"))]
cat(sprintf("clinical sex available for %d samples, deviating: %d\n", sum(!is.na(R$sex_3)), sum(!is.na(R$sex_3) & R$sex_3 != fcoalesce(R$sex_1, R$sex_2))))
Py <- fread(file.path(H, "AN_24_je_probe.csv")); SWp <- fread(file.path(H, "AN_24_gmm_schwellen.csv"))
m <- merge(R[, .(probe, ie_R = ie_pct_trm, sex_R = sex)], Py[, .(probe, ie_py = ie_pct_trm, sex_py = sex)], by = "probe")
cat(sprintf("sex equal: %d/%d (conflicts R: %d)\n", sum(m$sex_R == m$sex_py), nrow(m), sum(R$sex == "Konflikt")))
cat(sprintf("thresholds mclust − sklearn, max |Δ|: CD94 %.3f, CD39 %.3f, CD103 %.3f\n", max(abs(SW$CD94 - SWp$CD94_schwelle)), max(abs(SW$CD39 - SWp$CD39_schwelle)), max(abs(SW$CD103 - SWp$CD103_schwelle))))
print(cbind(SW[, .(run, CD94_R = round(CD94, 3), CD39_R = round(CD39, 3), CD103_R = round(CD103, 3))], SWp[, .(CD94_py = round(CD94_schwelle, 3), CD39_py = round(CD39_schwelle, 3), CD103_py = round(CD103_schwelle, 3))]))
cat(sprintf("IE-TRM %% per sample: correlation R/Python %.3f, Median |Δ| %.2f percentage points\n", cor(m$ie_R, m$ie_py, use = "complete"), median(abs(m$ie_R - m$ie_py), na.rm = TRUE)))
for (gw in c("Ad0", "Ad1")) { d <- R[ad == gw & sex %in% c("w", "m")]
  p <- wilcox.test(d[sex == "w", ie_pct_trm], d[sex == "m", ie_pct_trm], exact = FALSE, correct = TRUE)$p.value
  cat(sprintf("R (own mclust thresholds) w vs m %s: Median w %.2f, m %.2f, p %.3f\n", ifelse(gw == "Ad0", "normal", "Adenom"), median(d[sex == "w", ie_pct_trm], na.rm = TRUE), median(d[sex == "m", ie_pct_trm], na.rm = TRUE), p)) }
# all tests of AN_24_tests.csv recalculated on the Python values (checks the statistics only)
S <- fread(file.path(H, "AN_24_tests.csv"))
# Mann-Whitney with the rule of SciPy (method "auto"): exact if the smaller group has at most 8 values and there are no ties; at least 3 values per group
mwt <- function(a, b) { a <- a[is.finite(a)]; b <- b[is.finite(b)]; if (length(a) < 3 || length(b) < 3) return(NA_real_)
  suppressWarnings(wilcox.test(a, b, exact = min(length(a), length(b)) <= 8 && !anyDuplicated(c(a, b)), correct = TRUE)$p.value) }
TR <- list(); add <- function(an, g, v, p) TR[[length(TR) + 1]] <<- data.table(analyse = an, groesse = g, vergleich = v, p_R = p)
for (an in unique(S$analyse)) for (g in c("ie_pct_trm", "ie_pct_T", "trm_pct_T")) {
  d <- Py[sex %in% c("w", "m") & (an == "alle Proben" | !foxp3_artefakt), .(spender, sex, gewebe, v = get(g))]
  for (gw in c("normal", "Adenom")) add(an, g, sprintf("w vs m (%s)", gw), mwt(d[gewebe == gw & sex == "w", v], d[gewebe == gw & sex == "m", v]))
  m1 <- d[is.finite(v), .(v = mean(v)), by = .(spender, sex)]; add(an, g, "w vs m (Spendermittel)", mwt(m1[sex == "w", v], m1[sex == "m", v]))
  w2 <- merge(d[gewebe == "normal" & is.finite(v), .(spender, sex, n = v)], d[gewebe == "Adenom" & is.finite(v), .(spender, a = v)], by = "spender")
  if (nrow(w2)) { add(an, g, "Δ Adenom − normal: w vs m", mwt(w2[sex == "w", a - n], w2[sex == "m", a - n])); add(an, g, "Adenom vs normal (gepaart, alle)", fap_wilcox(w2$a, w2$n)) } }
TR <- rbindlist(TR); MT <- merge(S, TR, by = c("analyse", "groesse", "vergleich")); fap_rows("tests", nrow(S), nrow(TR), nrow(MT)); fap_same("p of all tests", MT$p, MT$p_R)
fap_rows("samples", nrow(m), nrow(Py)); fap_ok("sex of every sample", all(m$sex_R == m$sex_py))
# mclust and scikit-learn give different mixture thresholds (docs/PIPELINE.md, known limitations): only gross deviations count as failure
fap_ok("IE-TRM with own thresholds: correlation at least 0.8", cor(m$ie_R, m$ie_py, use = "complete") >= 0.8); fap_ok("IE-TRM with own thresholds: median difference at most 2 percentage points", median(abs(m$ie_R - m$ie_py), na.rm = TRUE) <= 2)
fap_finish()
