# ADD_R13 - independent R check of ADD_13: patients from the sample lists, age and sex from the local tables, kruskal.test, fisher.test (exact, r x c), wilcox.test. Tolerance 1e-9.
suppressMessages({library(data.table); library(readxl)})
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "common", "fapcfg.R")); chr <- list(character = "spender")
AL <- as.data.table(read_excel(fap_ref("AGE_TABLE"), sheet = "Alter", col_types = "text"))[!is.na(Pseudonym_ID), .(spender = fap_pad(trimws(Pseudonym_ID)), age = as.numeric(Alter_bei_Entnahme_Jahre))]
SX <- fread(file.path(fap_stage("nkt_analysis"), "AN_24_geschlecht_je_spender.csv"), colClasses = "character")[, .(spender = fap_pad(spender), sex)]
Py <- fread(file.path(fap_stage("additional"), "run_balance", "ADD_13_run_balance.csv")); N1 <- fread(file.path(fap_stage("nkt_analysis"), "AN_02_proben.csv"), colClasses = chr)[!(fap_pad(spender) %in% fap_excluded_donors())]
M1 <- fread(file.path(fap_stage("mac_spigelman"), "MSP_01_proben.csv"), colClasses = chr)[kleine_probe == FALSE]
R <- rbindlist(lapply(list(list("NK/T", N1, file.path(fap_stage("nkt_spigelman"), "SP_01_klinik_je_spender.csv")), list("MAC", M1, file.path(fap_stage("mac_spigelman"), "MSP_01_klinik_je_spender.csv"))), function(z) {
  P <- unique(z[[2]][, .(spender = fap_pad(spender), run)]); fap_ok(paste(z[[1]], "one run per patient"), !anyDuplicated(P$spender) && nrow(P) > 0)
  K <- fread(z[[3]], colClasses = chr); P[, age := AL$age[match(spender, AL$spender)]]; P[, sex := SX$sex[match(spender, SX$spender)]]; P[, s := as.numeric(K$P1_summe[match(spender, fap_pad(K$spender))])]
  S <- P[sex %in% c("w", "m")]; k1 <- kruskal.test(age ~ factor(run), P); k2 <- kruskal.test(s ~ factor(run), P); f <- fisher.test(table(S$sex, S$run), workspace = 2e7); w <- suppressWarnings(wilcox.test(S[sex == "w", s], S[sex == "m", s], exact = FALSE, correct = TRUE))
  data.table(panel = z[[1]], comparison = c("age by run", "Spigelman sum by run", "sex by run", "Spigelman sum by sex"), n = c(P[!is.na(age), .N], P[!is.na(s), .N], nrow(S), S[!is.na(s), .N]),
             statistic = c(k1$statistic, k2$statistic, NA, w$statistic), p = c(k1$p.value, k2$p.value, f$p.value, w$p.value)) }))
X <- merge(R, Py, by = c("panel", "comparison"), suffixes = c("", "_py")); fap_rows("comparisons", nrow(X), nrow(R), nrow(Py)); for (k in c("n", "statistic", "p")) fap_same(k, X[[k]], X[[paste0(k, "_py")]])
fap_finish()
