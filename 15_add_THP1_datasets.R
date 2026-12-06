# =====================================================================
# 15_add_THP1_datasets.R
# Adds the THP-1 datasets GSE273627, GSE140235 and GSE201354 (stimulated versus control) to the
# per-dataset results, in the same format as the earlier datasets (data.frame: gene, logFC, SE, P, FDR;
# list key "<GSE>|M1-ctrl").
#
# Inclusion criteria (applied to every candidate series):
#   1. unmodified THP-1 cells with vehicle-only control arms
#   2. control and M1 (LPS + IFN-gamma) arms in the same experiment, protocol and time point
#   3. main analysis at 24 h; other time points are used in sensitivity analyses only
#   4. at least 2 biological replicates per arm
#   5. one laboratory / protocol = one dataset
#
# Datasets added:
#   main         GSE273627 (24 h, raw counts, n = 3), GSE140235 (TPM, n = 2), GSE201354 (0 h versus 24 h, Salmon counts, n = 2)
#   sensitivity  GSE273627 at 48 h and 72 h
#
# Input files (relative to the working folder, which also contains de/ and de_pc01/):
#   new_data/GSE273627_raw_counts_matrix.txt.gz
#   new_data/GSE140235_RAW.tar            (extracted by the script)
#   new_data/GSE201354_RAW.tar            (extracted by the script; contains the four quant.sf.gz files)
#
# Packages (once):  BiocManager::install(c("limma","edgeR","org.Hs.eg.db","tximport","biomaRt"))
# =====================================================================
suppressMessages({library(limma); library(edgeR); library(org.Hs.eg.db); library(AnnotationDbi)})
options(stringsAsFactors = FALSE, width = 200)
ND <- "new_data"
stopifnot(file.exists("de/de_all.rds"))
if (!file.exists("de/de_all_backup_before15.rds")) file.copy("de/de_all.rds", "de/de_all_backup_before15.rds")
de  <- readRDS("de/de_all.rds")
dep <- if (file.exists("de_pc01/de_all.rds")) readRDS("de_pc01/de_all.rds") else list()
rd  <- c("CXCL8", "IL6", "TNF", "IL1B")

# ---------------- helpers ----------------
tab_from_fit <- function(fit) data.frame(gene = rownames(fit), logFC = fit$coefficients[, 1],
  SE = fit$stdev.unscaled[, 1] * sqrt(fit$s2.post), P = fit$p.value[, 1],
  FDR = p.adjust(fit$p.value[, 1], "BH"), row.names = NULL)

dedupe <- function(m) {                       # one row per gene symbol: keep the row with the highest mean
  m <- m[!is.na(rownames(m)) & rownames(m) != "", , drop = FALSE]
  m <- m[order(rowMeans(m), decreasing = TRUE), , drop = FALSE]
  m[!duplicated(rownames(m)), , drop = FALSE]
}
ens2sym <- function(ids) {                    # Ensembl gene ID -> current HGNC symbol (by ID, not by the old symbol in the file)
  ids <- sub("\\..*$", "", ids)
  s <- suppressMessages(mapIds(org.Hs.eg.db, keys = unique(ids), keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first"))
  unname(s[ids])
}
de_counts <- function(cnt, grp) {             # raw counts -> edgeR filter -> voom -> limma
  grp <- factor(grp, levels = c("ctrl", "M1"))
  y <- DGEList(counts = cnt); y <- y[filterByExpr(y, group = grp), , keep.lib.sizes = FALSE]; y <- calcNormFactors(y)
  design <- model.matrix(~0 + grp); colnames(design) <- c("ctrl", "M1")
  v <- voom(y, design); fit <- lmFit(v, design)
  fit <- eBayes(contrasts.fit(fit, makeContrasts(M1 - ctrl, levels = design)))
  tab_from_fit(fit)
}
de_logexpr <- function(lx, grp) {             # log2(TPM + pseudo-count) -> limma (trend)
  grp <- factor(grp, levels = c("ctrl", "M1")); design <- model.matrix(~0 + grp); colnames(design) <- c("ctrl", "M1")
  fit <- lmFit(lx, design)
  fit <- eBayes(contrasts.fit(fit, makeContrasts(M1 - ctrl, levels = design)), trend = TRUE)
  tab_from_fit(fit)
}
add <- function(name, tab, store = "de") {
  key <- paste0(name, "|M1-ctrl")
  if (store == "de") de[[key]] <<- tab else dep[[key]] <<- tab
  dir.create(store, showWarnings = FALSE)
  write.csv(tab, file.path(store, paste0("de_", name, "_M1-ctrl.csv")), row.names = FALSE)
  r <- tab[tab$gene %in% rd, c("gene", "logFC")]
  cat(sprintf("%-18s [%s] %6d genes | sanity (readouts only, not used for selection): %s\n", name, store, nrow(tab),
      paste(r$gene, round(r$logFC, 2), collapse = "  ")))
}
step <- function(label, expr) tryCatch(expr, error = function(e) cat("\n!!", label, "FAILED:", conditionMessage(e), "\n"))

# ---------------- 1) GSE273627: raw counts, 24 h (main), 48 h / 72 h (sensitivity) ----------------
step("GSE273627", {
  x <- read.delim(gzfile(file.path(ND, "GSE273627_raw_counts_matrix.txt.gz")), check.names = FALSE)
  isnum <- sapply(x, is.numeric); chr <- names(x)[!isnum]
  m <- as.matrix(x[, isnum, drop = FALSE]); storage.mode(m) <- "numeric"
  if (length(chr) == 0) { ids <- rownames(x) } else {
    sym_col <- NULL; for (cc in chr) if (mean(grepl("^ENSG", x[[cc]])) < 0.5) { sym_col <- cc; break }
    ids <- if (!is.null(sym_col)) x[[sym_col]] else x[[chr[1]]] }
  rownames(m) <- if (mean(grepl("^ENSG", ids)) > 0.5) ens2sym(ids) else ids
  m <- dedupe(m); cn <- colnames(m); cat("GSE273627 columns:", paste(head(cn, 4), collapse = ", "), "...\n")
  if (any(grepl("^GSM", cn))) {               # column names are GSM IDs: GSM8434062..GSM8434088 = (24h,48h,72h) x (ctrl,M1,IL4/13) x 3 reps
    idx <- as.integer(sub("GSM", "", cn)) - 8434062L
    cond <- c("ctrl", "M1", "M2")[(idx %/% 3) %% 3 + 1]; tp <- c("24h", "48h", "72h")[idx %/% 9 + 1]
  } else {
    cond <- ifelse(grepl("no_treatment", cn), "ctrl", ifelse(grepl("LPS_INF", cn), "M1", "M2"))
    tp <- sub(".*_(\\d+h).*", "\\1", cn) }
  for (t in c("24h", "48h", "72h")) {
    sel <- tp == t & cond %in% c("ctrl", "M1")
    cat(t, ": ctrl =", sum(cond[sel] == "ctrl"), " M1 =", sum(cond[sel] == "M1"), "\n")
    add(if (t == "24h") "GSE273627" else paste0("GSE273627-", t), de_counts(round(m[, sel]), cond[sel]))
  }
})

# ---------------- 2) GSE140235: TPM, DMSO arms only (panobinostat arms and IL-4 arms are not used) ----------------
step("GSE140235", {
  d <- file.path(ND, "GSE140235"); if (!dir.exists(d)) untar(file.path(ND, "GSE140235_RAW.tar"), exdir = d)
  fs <- list.files(d, pattern = "\\.txt\\.gz$", full.names = TRUE)
  fs <- fs[grepl("CTRL_DMSO", basename(fs)) | grepl("IFNyLPS_DMSO", basename(fs))]
  stopifnot(length(fs) == 4)
  grp <- ifelse(grepl("CTRL_DMSO", basename(fs)), "ctrl", "M1")
  L <- lapply(fs, function(f) { t <- read.delim(gzfile(f), check.names = FALSE); setNames(t$TPM, t[["Gene ID"]]) })
  m <- do.call(cbind, L); colnames(m) <- basename(fs)
  rownames(m) <- ens2sym(rownames(m)); m <- dedupe(m)                    # mapped by Ensembl ID (the file uses old symbols such as IL8)
  m <- m[rowSums(m >= 1) >= 2, ]                                         # expression filter: TPM >= 1 in at least 2 of the 4 samples
  add("GSE140235", de_logexpr(log2(m + 1),   grp), "de")                 # pseudo-count 1  -> de/
  add("GSE140235", de_logexpr(log2(m + 0.1), grp), "de_pc01")            # pseudo-count 0.1 -> de_pc01/ (used when USE_PC01 <- TRUE)
})

# ---------------- 3) GSE201354: Salmon counts, THP1_WT_LPIF 0 min (ctrl) vs 1440 min = 24 h (M1) ----------------
step("GSE201354", {
  suppressMessages({library(tximport); library(biomaRt)})
  d <- file.path(ND, "GSE201354"); if (!dir.exists(d)) untar(file.path(ND, "GSE201354_RAW.tar"), exdir = d)
  sf <- list.files(d, pattern = "quant\\.sf(\\.gz)?$", full.names = TRUE)
  grp <- ifelse(grepl("_0000_", basename(sf)), "ctrl", ifelse(grepl("_1440_", basename(sf)), "M1", NA))
  sf <- sf[!is.na(grp)]; grp <- grp[!is.na(grp)]; names(sf) <- basename(sf); stopifnot(length(sf) == 4)
  mart <- useEnsembl("genes", dataset = "hsapiens_gene_ensembl")
  t2g <- getBM(attributes = c("ensembl_transcript_id", "external_gene_name"), mart = mart)
  colnames(t2g) <- c("TXNAME", "GENEID"); t2g <- t2g[t2g$GENEID != "", ]
  txi <- tximport(sf, type = "salmon", tx2gene = t2g, ignoreTxVersion = TRUE)
  add("GSE201354", de_counts(dedupe(round(txi$counts)), grp))
})

# ---------------- save ----------------
saveRDS(de,  "de/de_all.rds")
saveRDS(dep, "de_pc01/de_all.rds")
cat("\nSaved. THP-1 list now available in de_all.rds:", paste(grep("^(GSE159112|GSE234829|E-MTAB-5917|GSE273627|GSE140235|GSE201354)", names(de), value = TRUE), collapse = ", "), "\n")
cat("Next: copy 18_final_pipeline.R to 19_extended_pipeline.R and change two lines (see the instructions).\n")
