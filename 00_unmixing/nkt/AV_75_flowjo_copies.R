# AV_75 - FlowJo copies of the AutoSpectral FCS files in the channel format of the instrument files.
# Same events in the same order as the raw and AutoSpectral FCS files, so that gates can be transferred to any unmixed version as event indices.
# Channel names, descriptions and ranges ($PnN, $PnS, $PnR, $PnD) are taken from a template FCS file; AF is stored as "AF-A", "AF Index" is linear.
# Instrument and sample keywords ($DATE, $BTIM, $CYT, $CYTSN, $SMNO, WELLID, $CELLS, $SRC, $OP, $EXP, $SYS, $TIMESTEP) come from the matching raw file.
# Usage: Rscript AV_75_flowjo_copies.R <AutoSpectral FCS folder> <raw folder> <output folder> ["halbB" for half B of the unstained samples]
SRC <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))); source(file.path(SRC, "..", "..", "common", "fapcfg.R"))
suppressMessages({ library(flowCore) })
a <- commandArgs(TRUE); EIN <- a[1]; RAW <- a[2]; AUS <- a[3]; HALBB <- length(a) >= 4 && a[4] == "halbB"
dir.create(AUS, recursive = TRUE, showWarnings = FALSE)
V7 <- read.FCS(fap_ref("NKT_TEMPLATE_FCS"),
               transformation = FALSE, truncate_max_range = FALSE, which.lines = 1:10)
kv <- keyword(V7); pv <- pData(parameters(V7))
# AutoSpectral column name -> template channel (same order: scatter 1-6, markers 7-39 = order of the spectra, TIME 40)
MK <- c("Viability", "CD45", "CD45RA", "CD25", "CD4", "CD69", "NKp80", "TCRgd", "HLA-DR", "CD56", "c-kit", "CD278", "CD8a", "Lineage", "CXCR5", "NKp44", "GranzymeB",
        "FOXP3", "CD49a", "TIM-3", "CD45RO", "AndrogenR", "CD127", "TIGIT", "EstrogenR", "CRTH2", "CD94", "PD-1", "CD39", "CD223", "CD38", "CD103", "CD3")
stopifnot(length(MK) == 33, nrow(pv) == 40)
ZU <- c(setNames(pv$name[1:6], pv$name[1:6]), setNames(pv$name[7:39], MK), TIME = "TIME")
ZIEL <- c("FSC-A", "FSC-H", "FSC-W", "SSC-A", "SSC-H", "SSC-W", MK, "AF", "AF Index", "TIME")
SCHL <- c("$DATE", "$BTIM", "$ETIM", "$CYT", "$CYTSN", "$SMNO", "$WELLID", "$PLATENAME", "$PROJ", "$CELLS", "$SRC", "$OP", "$EXP", "$SYS", "$TIMESTEP")
for (f in sort(list.files(EIN, "\\.fcs$", full.names = TRUE))) {
  X <- exprs(read.FCS(f, transformation = FALSE, truncate_max_range = FALSE))
  fr <- list.files(RAW, paste0("^", substr(basename(f), 1, 3), " .* Raw\\.fcs$"), full.names = TRUE); stopifnot(length(fr) == 1)
  kr <- keyword(read.FCS(fr, transformation = FALSE, truncate_max_range = FALSE, which.lines = 1:10))
  M <- X[, ZIEL]; nn <- c(unname(ZU[ZIEL[1:39]]), "AF-A", "AF Index", "TIME")
  ss <- c(pv$desc[match(nn[1:39], pv$name)], "AF : AutoSpectral - Area", "AF Index : AutoSpectral", pv$desc[40])
  rr <- c(pv$range[match(nn[1:39], pv$name)], 1e6, max(64, 2^ceiling(log2(max(M[, "AF Index"]) + 1))), pv$range[40])
  colnames(M) <- nn
  par <- Biobase::AnnotatedDataFrame(data.frame(name = nn, desc = ss, range = rr, minRange = 0, maxRange = rr, row.names = paste0("$P", seq_along(nn)), stringsAsFactors = FALSE))
  ff <- flowFrame(M, par)
  kw <- list(); for (k in SCHL) if (!is.null(kr[[k]])) kw[[k]] <- kr[[k]]
  for (i in seq_along(nn)) {
    kw[[sprintf("$P%dN", i)]] <- nn[i]; kw[[sprintf("$P%dS", i)]] <- ss[i]; kw[[sprintf("$P%dR", i)]] <- format(rr[i], scientific = FALSE)
    kw[[sprintf("$P%dD", i)]] <- if (nn[i] %in% c("TIME", "AF Index")) sprintf("Linear,0,%s", format(rr[i], scientific = FALSE)) else "Logarithmic,6,1"
    kw[[sprintf("$P%dE", i)]] <- "0,0"
  }
  aus <- file.path(AUS, sub("\\.fcs$", " AS.fcs", basename(f)))
  kw[["$FIL"]] <- basename(aus); kw[["AUTOSPECTRAL_FASSUNG"]] <- basename(EIN); kw[["AUTOSPECTRAL_QUELLE"]] <- basename(f)
  if (HALBB) kw[["AUTOSPECTRAL_HINWEIS"]] <- "unstained: half B only (odd events 1,3,5,...; half A for the AF library)"
  keyword(ff) <- kw
  suppressWarnings(write.FCS(ff, aus))
  cat(basename(aus), nrow(M), "Ereignisse\n")
}
