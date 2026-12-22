# MB_01 - FlowJo copies of one unmixed version of a MAC run in the channel format of the instrument files (names, descriptions, ranges from a template FCS).
# Same events in the same order as the raw file, so that gates can be transferred to any unmixed version as event indices.
# Usage: Rscript MB_01_flowjo_copies.R <run> <version>   -> MAC_Run_<r>_entmischt/FlowJo_<version>/{gefaerbt,ungefaerbt_haelfteB}/
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "..", "common", "fapcfg.R"))
suppressMessages({ library(flowCore) })
V <- FAP_DATA
a <- commandArgs(TRUE); RUN <- a[1]; FAS <- a[2]; RAW <- file.path(V, paste0("MAC_Run_", RUN)); E <- file.path(V, paste0("MAC_Run_", RUN, "_entmischt"))
VOR <- read.FCS(fap_ref("MAC_TEMPLATE_FCS"), transformation = FALSE, truncate_max_range = FALSE, which.lines = 1:10)
pv <- pData(parameters(VOR)); MK <- read.csv(fap_ref("MAC_SPECTRA_V3"), check.names = FALSE)$marker
stopifnot(length(MK) == 33, nrow(pv) == 40)
FL <- read.csv(fap_ref("MAC_MARKER_FLUOROCHROME"))
stopifnot(identical(as.character(unname(sub("-A$", "", pv$name[7:39]))), FL$fluorochrom[match(MK, FL$marker)]))
ZU <- c(setNames(pv$name[1:6], pv$name[1:6]), setNames(pv$name[7:39], MK))
ZIEL <- c("FSC-A", "FSC-H", "FSC-W", "SSC-A", "SSC-H", "SSC-W", MK, "AF", "AF Index", "TIME")
SCHL <- c("$DATE", "$BTIM", "$ETIM", "$CYT", "$CYTSN", "$SMNO", "$WELLID", "$PLATENAME", "$PROJ", "$CELLS", "$SRC", "$OP", "$EXP", "$SYS", "$TIMESTEP")
for (art in c("gefaerbt", "ungefaerbt_haelfteB")) {
  EIN <- file.path(E, if (art == "gefaerbt") "FCS" else "FCS_ungefaerbt_B", FAS); AUS <- file.path(E, paste0("FlowJo_", FAS), art); dir.create(AUS, recursive = TRUE, showWarnings = FALSE)
  for (f in sort(list.files(EIN, "\\.fcs$", full.names = TRUE))) {
    aus <- file.path(AUS, sub("\\.fcs$", " AS.fcs", basename(f))); if (file.exists(aus)) stop("file exists: ", aus)
    X <- exprs(read.FCS(f, transformation = FALSE, truncate_max_range = FALSE))
    fr <- list.files(RAW, paste0("^", substr(basename(f), 1, 3), " .* Raw\\.fcs$"), full.names = TRUE); stopifnot(length(fr) == 1)
    kr <- keyword(read.FCS(fr, transformation = FALSE, truncate_max_range = FALSE, which.lines = 1:10))
    M <- X[, ZIEL]; nn <- c(unname(ZU[ZIEL[1:39]]), "AF-A", "AF Index", "TIME")
    ss <- c(pv$desc[match(nn[1:39], pv$name)], "AF : AutoSpectral - Area", "AF Index : AutoSpectral", pv$desc[40])
    rr <- c(pv$range[match(nn[1:39], pv$name)], 1e6, max(64, 2^ceiling(log2(max(M[, "AF Index"]) + 1))), pv$range[40])
    colnames(M) <- nn
    par <- Biobase::AnnotatedDataFrame(data.frame(name = nn, desc = ss, range = rr, minRange = 0, maxRange = rr, row.names = paste0("$P", seq_along(nn)), stringsAsFactors = FALSE))
    ff <- flowFrame(M, par); kw <- list(); for (k in SCHL) if (!is.null(kr[[k]])) kw[[k]] <- kr[[k]]
    for (i in seq_along(nn)) {
      kw[[sprintf("$P%dN", i)]] <- nn[i]; kw[[sprintf("$P%dS", i)]] <- ss[i]; kw[[sprintf("$P%dR", i)]] <- format(rr[i], scientific = FALSE)
      kw[[sprintf("$P%dD", i)]] <- if (nn[i] %in% c("TIME", "AF Index")) sprintf("Linear,0,%s", format(rr[i], scientific = FALSE)) else "Logarithmic,6,1"; kw[[sprintf("$P%dE", i)]] <- "0,0" }
    kw[["$FIL"]] <- basename(aus); kw[["AUTOSPECTRAL_FASSUNG"]] <- FAS; kw[["AUTOSPECTRAL_QUELLE"]] <- basename(f)
    if (art != "gefaerbt") kw[["AUTOSPECTRAL_HINWEIS"]] <- "unstained: half B only (odd events 1,3,5,...)"
    keyword(ff) <- kw; suppressWarnings(write.FCS(ff, aus)) } }
cat("run", RUN, FAS, "FlowJo copies written\n")
