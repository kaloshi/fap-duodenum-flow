# fapcfg.R - central configuration for the R scripts; same interface as common/fapcfg.py (see the description there).
# Usage: source(file.path(<script folder>, "..", "common", "fapcfg.R"))
FAP_REPO <- local({ f <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (is.null(f)) Sys.getenv("FAP_REPO", ".") else normalizePath(file.path(dirname(f), ".."), mustWork = FALSE) })

fap_need <- function(name) {
  v <- Sys.getenv(name)
  if (!nzchar(v)) stop(sprintf("environment variable %s is not set (see config/paths.example.env)", name))
  path.expand(v)
}

FAP_DATA <- path.expand(Sys.getenv("FAP_DATA_ROOT"))
FAP_WORK <- path.expand(Sys.getenv("FAP_WORK_ROOT", if (nzchar(FAP_DATA)) file.path(FAP_DATA, "analysis") else ""))

FAP_STAGES <- c(
  nkt_gating = "01a_nkt_gating", nkt_artefacts = "01b_nkt_artefacts",
  nkt_analysis = "02a_nkt_analysis", nkt_bcells = "02b_nkt_bcells", nkt_final = "02c_nkt_final",
  nkt_spigelman = "03_nkt_spigelman", nkt_spigelman_input = "03_nkt_spigelman/input_filtered",
  mac_base = "04_mac", mac_unmixing = "04a_mac_unmixing", mac_qc = "04b_mac_residual_spillover", mac_cd45 = "04c_mac_cd45_events",
  mac_stage1_reference = "04d_mac_stage1_reference", mac_stage2_reference = "04e_mac_stage2_reference", mac_projection = "04h_mac_projected_run",
  mac_stage1 = "04d_mac_stage1", mac_stage2 = "04e_mac_stage2", mac_spigelman = "04f_mac_spigelman", mac_adenoma = "04g_mac_adenoma_normal",
  spigelman_groups = "05_spigelman_groups", figures = "06_figures_tables", additional = "07_additional_analyses")

fap_stage <- function(key, create = TRUE) {
  p <- Sys.getenv(paste0("FAP_STAGE_", toupper(key)))
  if (!nzchar(p)) {
    if (!nzchar(FAP_WORK)) stop("FAP_WORK_ROOT or FAP_DATA_ROOT is not set (see config/paths.example.env)")
    p <- file.path(FAP_WORK, FAP_STAGES[[key]])
  }
  p <- path.expand(p)
  if (create) dir.create(p, recursive = TRUE, showWarnings = FALSE)
  p
}

fap_ref <- function(key) fap_need(paste0("FAP_REF_", toupper(key)))

# folder of an FCS file named in a FlowJo workspace: the stored folder if it exists, otherwise the part from NK_Run_/MAC_Run_ onwards below FAP_DATA_ROOT
fap_fcs_dir <- function(uri) vapply(unique(dirname(gsub("\\\\", "/", vapply(sub("^file:", "", uri), utils::URLdecode, "")))), function(d) {
  q <- file.path(FAP_DATA, sub("^.*/((NK|MAC)_Run_[0-9].*)$", "\\1", d)); if (!dir.exists(q) && dir.exists(d)) return(d); if (!dir.exists(q)) stop("FCS folder of the workspace not found below FAP_DATA_ROOT: ", basename(d)); q }, "", USE.NAMES = FALSE)

fap_yaml <- function(path, template) {
  path <- path.expand(path)
  if (!file.exists(path)) stop(sprintf("%s not found - copy %s and fill it in locally", path, template))
  # keep codes such as 0012 as text: read all integers with leading zero as strings
  yaml::read_yaml(path, handlers = list("int#oct" = function(x) x,
    "bool#yes" = function(x) if (x %in% c("y", "Y")) x else TRUE, "bool#no" = function(x) if (x %in% c("n", "N")) x else FALSE))   # y and n are keys, not yes/no
}
fap_env_or <- function(name, default) { v <- Sys.getenv(name); if (nzchar(v)) v else default }
fap_cohort <- function() fap_yaml(fap_env_or("FAP_COHORT", file.path(FAP_REPO, "config", "cohort.yml")), "config/cohort.example.yml")
fap_settings <- function() fap_yaml(fap_env_or("FAP_SETTINGS", file.path(FAP_REPO, "config", "settings.yml")), "config/settings.yml")
fap_clinical_sources <- function() {   # relative paths count from the folder of the YAML file
  f <- path.expand(fap_env_or("FAP_CLINICAL_SOURCES", file.path(FAP_REPO, "config", "clinical_sources.yml"))); x <- fap_yaml(f, "config/clinical_sources.example.yml")
  x$sex_sources <- lapply(x$sex_sources, function(q) { q$path <- path.expand(q$path); if (!startsWith(q$path, "/")) q$path <- file.path(dirname(normalizePath(f)), q$path); q }); x
}
fap_decision <- function(name) fap_yaml(file.path(fap_env_or("FAP_DECISIONS", file.path(FAP_REPO, "config", "decisions")), name), file.path("config/decisions_example", name))

# ---- cohort helpers
fap_pad <- function(x) { x <- as.character(x); ifelse(nchar(x) < 4, paste0(strrep("0", pmax(0, 4 - nchar(x))), x), x) }
fap_runs <- function(panel) { r <- fap_cohort()$runs
  if (panel == "mac") sort(as.integer(c(unlist(r$mac_reference), if (nzchar(Sys.getenv("FAP_MAC_WITHOUT_PROJECTED"))) NULL else unlist(r$mac_projected)))) else as.integer(unlist(r[[panel]])) }
fap_donor <- function(code) { k <- fap_cohort()$donor_corrections; code <- fap_pad(code)
  if (length(k)) for (a in names(k)) code[code == fap_pad(a)] <- fap_pad(k[[a]]); code }
fap_tissue <- function(sample, parsed) { k <- unlist(fap_cohort()$tissue_corrections); i <- match(sample, names(k)); ifelse(is.na(i), parsed, k[i]) }
fap_excluded_donors <- function() fap_pad(unlist(fap_cohort()$excluded_donors))
fap_excluded_samples <- function(probe, spender) probe[fap_pad(spender) %in% fap_excluded_donors()]
fap_artefact_samples <- function() as.character(unlist(fap_cohort()$foxp3_artefact_samples))

# ---- readout names used in figures and tables (common/label_keys.yml)
fap_rename_keys <- function(x) { k <- unlist(yaml::read_yaml(file.path(FAP_REPO, "common", "label_keys.yml"))$keys); k <- k[order(-nchar(names(k)))]
  for (i in seq_along(k)) { hit <- grepl(names(k)[i], x, fixed = TRUE) & !grepl("\001", x, fixed = TRUE); x[hit] <- sub(names(k)[i], paste0("\001", k[i]), x[hit], fixed = TRUE) }
  gsub("\001", "", x, fixed = TRUE) }
fap_rename_cols <- function(d) { data.table::setnames(d, fap_rename_keys(names(d))); d }

# ---- names in stored tables: tables written by earlier versions carry an addition in brackets after the sublineage name "CD4 Gedaechtnis"; it is removed while
# a table is read (as in fapcfg.py). Scripts therefore call this fread, which wraps data.table::fread.
fap_current_names <- function(d) { f <- function(x) sub("(CD4 (Gedaechtnis|memory)) \\([^()%]*CD69\\+\\)", "\\1", x)
  if (any(f(names(d)) != names(d))) data.table::setnames(d, f(names(d)))
  for (j in which(vapply(d, is.character, NA))) { u <- unique(d[[j]]); if (any(f(u) != u, na.rm = TRUE)) data.table::set(d, j = j, value = f(u)[match(d[[j]], u)]) }
  d }
fread <- function(...) fap_current_names(data.table::fread(...))

# ---- parquet: arrow if installed, otherwise nanoparquet
fap_parquet <- function(file, cols = NULL) { d <- if (requireNamespace("arrow", quietly = TRUE)) { if (is.null(cols)) arrow::read_parquet(file) else arrow::read_parquet(file, col_select = tidyselect::all_of(cols)) } else nanoparquet::read_parquet(file, col_select = cols)
  data.table::as.data.table(d) }

# ---- paired Wilcoxon test with the rule used in Python: exact for n < 50 without ties or zero differences, otherwise normal approximation with tie and
# continuity correction. `exact` is set explicitly because R >= 4.6 computes an exact conditional test also with ties.
fap_wilcox <- function(b, a) { d <- b - a; dz <- d[d != 0]; if (!length(dz)) return(1)
  ex <- length(dz) < 50 && !anyDuplicated(abs(dz)) && length(dz) == length(d)
  suppressWarnings(wilcox.test(b, a, paired = TRUE, exact = ex, correct = TRUE)$p.value) }

# ---- outcome of the checks in tests/: every comparison is registered; fap_finish() ends with exit status 1 if one failed or if nothing was compared
FAP_RESULT <- new.env(); FAP_RESULT$n <- 0L; FAP_RESULT$bad <- character()
fap_dev <- function(a, b) {  # largest absolute difference; Inf if the lengths or the missing values differ or nothing is compared
  a <- as.numeric(a); b <- as.numeric(b)
  if (!length(a) || length(a) != length(b) || any(is.na(a) != is.na(b))) Inf else max(0, abs(a - b), na.rm = TRUE)
}
fap_ok <- function(name, cond) { ok <- isTRUE(cond); FAP_RESULT$n <- FAP_RESULT$n + 1L; if (!ok) { FAP_RESULT$bad <- c(FAP_RESULT$bad, name); cat("CHECK FAILED:", name, "\n") }; invisible(ok) }
fap_same <- function(name, a, b, tol = 1e-9) { d <- fap_dev(a, b); fap_ok(sprintf("%s (largest difference %.2e, tolerance %.0e)", name, d, tol), d <= tol) }
fap_rows <- function(name, ...) { n <- c(...); fap_ok(sprintf("%s (rows %s)", name, paste(n, collapse = " / ")), n[1] > 0 && all(n == n[1])) }
fap_finish <- function() {
  if (FAP_RESULT$n == 0L) fap_ok("no comparison was made", FALSE)
  if (length(FAP_RESULT$bad)) { cat(sprintf("CHECK FAILED (%d of %d comparisons)\n", length(FAP_RESULT$bad), FAP_RESULT$n)); quit(status = 1) }
  cat(sprintf("CHECK PASSED (%d comparisons)\n", FAP_RESULT$n))
}
