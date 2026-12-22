# MP1_05 - projection of one MAC run onto the existing stage-2 solution of the reference runs (reference assignments stay unchanged).
#  Step 1 (metacluster -> compartment): feature space of MS_02 - 25 type markers, arcsinh (stage-1 cofactors), scaling 1st-99th percentile over all cells,
#         cyCombine batch correction (batch = run, 8 x 8, "scale", seed 1234) over reference and new cells; majority vote of the k = 15 nearest reference cells.
#  Step 2 (fine clusters B / myeloid): feature space of MS_05 - compartment markers, uncorrected arcsinh, scaling 1st-99th percentile of the reference cells;
#         majority vote of the k = 15 nearest reference cells.
#  Mode "validate <run>": a reference run is treated as if it were new (reference = remaining runs) and compared with its own labels.
# Usage: Rscript MP1_05_projection.R [project | validate <run>]
suppressPackageStartupMessages({ library(data.table); library(cyCombine); library(FNN) })
a <- commandArgs(TRUE); MODE <- if (length(a)) a[1] else "project"; VRUN <- if (length(a) > 1) as.integer(a[2]) else NA_integer_
stopifnot(MODE %in% c("project", "validate"), MODE == "project" || !is.na(VRUN))
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "..", "common", "fapcfg.R"))
EIN <- file.path(fap_stage("mac_projection"), "input"); AUS <- file.path(fap_stage("mac_projection"), "projection"); dir.create(AUS, showWarnings = FALSE, recursive = TRUE)
ziel <- file.path(AUS, sprintf("MP1_05_%s_assignment.csv", MODE))
SEED <- 1234L; K <- 15L
TYP <- c("CD45", "BDCA2", "IgM", "CD16", "CD64", "CD206", "CD1c", "CD14", "HLA-DR", "CD24", "CD33", "CD138", "IgA", "CD123", "Lineage", "CD27", "CD163", "IgD", "CD11b", "CD11c", "CD1a", "CD19", "VSIG4", "CD68", "CD141")
MK_B <- c("CD19", "CD24", "CD27", "CD38", "IgM", "IgD", "IgA", "CD138", "HLA-DR", "CD11c", "CXCR3", "PD-L1")
MK_M <- c("CD14", "CD16", "CD11b", "CD11c", "CD33", "CD64", "CD68", "CD163", "CD206", "VSIG4", "CD1c", "CD1a", "CD141", "BDCA2", "CD123", "HLA-DR", "CD86")
REF <- fread(file.path(EIN, "MP1_04_reference.csv.gz"))
if (MODE == "validate") { NEU <- REF[run == VRUN]; REF <- REF[run != VRUN] } else NEU <- fread(file.path(EIN, "MP1_04_input.csv.gz"))
NEU <- NEU[, c("probe", "ev", "run", "gewicht", grep("^as_", names(NEU), value = TRUE)), with = FALSE]   # measured values only; labels are never taken from the new cells
mehrheit <- function(idx, lab) apply(matrix(lab[idx], nrow = nrow(idx)), 1, function(z) { t <- table(z); names(t)[which.max(t)] })
# ---- Schritt 1: meta20
ALLE <- rbind(REF[, c("probe", "ev", "run", paste0("as_", TYP)), with = FALSE], NEU[, c("probe", "ev", "run", paste0("as_", TYP)), with = FALSE])
skal <- function(x) { a <- quantile(x, .01); b <- quantile(x, .99); if (!is.finite(b - a) || b - a < 1e-12) rep(0, length(x)) else pmin(pmax((x - a) / (b - a), 0), 1) }
mk <- make.names(TYP)
ZS <- as.data.table(setNames(lapply(TYP, function(m) skal(ALLE[[paste0("as_", m)]])), mk))
df <- tibble::as_tibble(cbind(ZS, data.table(batch = as.character(ALLE$run), sample = ALLE$probe)))
set.seed(SEED); korr <- cyCombine::batch_correct(df, markers = mk, covar = NULL, xdim = 8, ydim = 8, seed = SEED, norm_method = "scale")
M <- as.matrix(as.data.table(korr)[, ..mk]); nref <- nrow(REF)
kn <- get.knnx(M[seq_len(nref), ], M[nref + seq_len(nrow(NEU)), ], k = K)$nn.index
NEU[, meta20 := as.integer(mehrheit(kn, REF$meta20))]
zu <- unique(REF[, .(meta20, gruppe_nutzer, komp)]); stopifnot(!anyDuplicated(zu$meta20))
NEU <- merge(NEU, zu, by = "meta20", all.x = TRUE, sort = FALSE)
# ---- Schritt 2: Feincluster B / Myeloid
NEU[, fein := NA_character_]
for (kk in list(list("B", MK_B), list("Myeloid", MK_M))) {
  r <- REF[komp == kk[[1]]]; n <- NEU[komp == kk[[1]], which = TRUE]; if (!length(n)) next
  q <- lapply(kk[[2]], function(m) quantile(r[[paste0("as_", m)]], c(.01, .99)))
  sk <- function(d) vapply(seq_along(kk[[2]]), function(j) { v <- d[[paste0("as_", kk[[2]][j])]]; qq <- q[[j]]; if (diff(qq) <= 0) rep(0, length(v)) else pmin(pmax((v - qq[1]) / diff(qq), 0), 1) }, numeric(nrow(d)))
  skm <- function(d) matrix(sk(d), nrow = nrow(d), ncol = length(kk[[2]]))
  idx <- get.knnx(skm(r), skm(NEU[n]), k = min(K, nrow(r)))$nn.index
  NEU[n, fein := mehrheit(idx, r$fein)] }
# ---- final labels as MS_10: fine cluster -> (lineage, subset); other compartments -> fixed labels
mf <- unique(REF[!is.na(fein) & fein != "", .(fein, hauptlinie, subset)]); mk2 <- unique(REF[is.na(fein) | fein == "", .(komp, hauptlinie, subset)])
stopifnot(!anyDuplicated(mf$fein), !anyDuplicated(mk2$komp))
NEU[, `:=`(hauptlinie = NA_character_, subset = NA_character_)]
NEU[!is.na(fein), c("hauptlinie", "subset") := mf[match(NEU[!is.na(fein), fein], mf$fein), .(hauptlinie, subset)]]
NEU[is.na(fein), c("hauptlinie", "subset") := mk2[match(NEU[is.na(fein), komp], mk2$komp), .(hauptlinie, subset)]]
stopifnot(!anyNA(NEU$hauptlinie))
fwrite(NEU[, .(probe, ev, run, meta20, gruppe_nutzer, komp, fein, hauptlinie, subset)], ziel)
cat(sprintf("%s: %d cells assigned; compartments: %s\n", MODE, nrow(NEU), paste(names(table(NEU$komp)), table(NEU$komp), collapse = ", ")))
if (MODE == "validate") {
  W <- merge(NEU[, .(probe, ev, meta20_p = meta20, komp_p = komp, fein_p = fein, hl_p = hauptlinie, sub_p = subset)],
             fread(file.path(EIN, "MP1_04_reference.csv.gz"))[run == VRUN, .(probe, ev, gewicht, meta20, komp, fein, hauptlinie, subset)], by = c("probe", "ev"))
  acc <- data.table(ebene = c("meta20", "Kompartiment", "Feincluster (B/Myeloid, Kompartiment richtig)", "Hauptlinie (final)", "Subset (final)"),
                    uebereinstimmung_pct = c(100 * mean(W$meta20_p == W$meta20), 100 * mean(W$komp_p == W$komp),
                                             100 * W[komp %in% c("B", "Myeloid") & komp_p == komp, mean(fein_p == fein)], 100 * mean(W$hl_p == W$hauptlinie), 100 * mean(W$sub_p == W$subset)),
                    n = c(nrow(W), nrow(W), W[komp %in% c("B", "Myeloid") & komp_p == komp, .N], nrow(W), nrow(W)))
  zus <- merge(W[, .(echt = sum(gewicht)), by = .(probe, hauptlinie)], W[, .(projiziert = sum(gewicht)), by = .(probe, hauptlinie = hl_p)], by = c("probe", "hauptlinie"), all = TRUE)
  zus[is.na(echt), echt := 0]; zus[is.na(projiziert), projiziert := 0]; zus[, gesamt := sum(echt), by = probe]
  zus[, `:=`(pct_echt = 100 * echt / gesamt, pct_projiziert = 100 * projiziert / gesamt)]
  fwrite(acc, file.path(AUS, "MP1_05_validate_agreement.csv")); fwrite(zus, file.path(AUS, "MP1_05_validate_fractions.csv"))
  fwrite(W[, .(probe, ev, meta20, meta20_p, komp, komp_p, fein, fein_p, hauptlinie, hl_p, subset, sub_p)], file.path(AUS, "MP1_05_validate_cells.csv.gz"))
  print(acc); cat(sprintf("max |Δ %% leukocytes| per sample × main lineage: %.2f percentage points\n", max(abs(zus$pct_echt - zus$pct_projiziert)))) }
