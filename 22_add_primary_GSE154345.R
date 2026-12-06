# =====================================================================
# 22_add_primary_GSE154345.R
# Adds the fifth dataset of primary human macrophages, GSE154345 (He et al. 2021, Cell Rep; PBMC-derived
# macrophages, M-CSF, day 6), to the per-dataset results.
# Contrast: PBMC_IFN_DMSO (IFN-gamma 20 ng/ml + LPS 10 ng/ml, 24 h) versus PBMC_CTRL_DMSO (BSA + DMSO), n = 2 versus 2.
# The panobinostat, trametinib and IL-4 arms are not used.
# Data: StringTie gene_abund files with TPM (same format as GSE140235), analysed as log2(TPM + 0.1) with limma-trend.
#
# Input: new_data/GSE154345_RAW.tar. Run from the working folder that contains de/ and de_pc01/.
# =====================================================================
suppressMessages({library(limma); library(org.Hs.eg.db); library(AnnotationDbi)})
options(stringsAsFactors = FALSE, width = 200)
ND <- "new_data"
stopifnot(file.exists("de/de_all.rds"))
if (!file.exists("de/de_all_backup_before22.rds")) file.copy("de/de_all.rds", "de/de_all_backup_before22.rds")
de  <- readRDS("de/de_all.rds")
dep <- if (file.exists("de_pc01/de_all.rds")) readRDS("de_pc01/de_all.rds") else list()
rd  <- c("CXCL8", "IL6", "TNF", "IL1B")

tab_from_fit <- function(fit) data.frame(gene = rownames(fit), logFC = fit$coefficients[, 1],
  SE = fit$stdev.unscaled[, 1] * sqrt(fit$s2.post), P = fit$p.value[, 1],
  FDR = p.adjust(fit$p.value[, 1], "BH"), row.names = NULL)
dedupe <- function(m) { m <- m[!is.na(rownames(m)) & rownames(m) != "", , drop = FALSE]
  m <- m[order(rowMeans(m), decreasing = TRUE), , drop = FALSE]; m[!duplicated(rownames(m)), , drop = FALSE] }
ens2sym <- function(ids) { ids <- sub("\\..*$", "", ids)
  s <- suppressMessages(mapIds(org.Hs.eg.db, keys = unique(ids), keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first"))
  unname(s[ids]) }
de_logexpr <- function(lx, grp) { grp <- factor(grp, levels = c("ctrl", "M1"))
  design <- model.matrix(~0 + grp); colnames(design) <- c("ctrl", "M1")
  fit <- lmFit(lx, design)
  fit <- eBayes(contrasts.fit(fit, makeContrasts(M1 - ctrl, levels = design)), trend = TRUE)
  tab_from_fit(fit) }
add <- function(name, tab, store = "de") {
  key <- paste0(name, "|M1-ctrl")
  if (store == "de") de[[key]] <<- tab else dep[[key]] <<- tab
  dir.create(store, showWarnings = FALSE)
  write.csv(tab, file.path(store, paste0("de_", name, "_M1-ctrl.csv")), row.names = FALSE)
  r <- tab[tab$gene %in% rd, c("gene", "logFC")]
  cat(sprintf("%-12s [%s] %6d genes | readouts (sanity only): %s\n", name, store, nrow(tab), paste(r$gene, round(r$logFC, 2), collapse = "  ")))
}

d <- file.path(ND, "GSE154345"); if (!dir.exists(d)) untar(file.path(ND, "GSE154345_RAW.tar"), exdir = d)
fs <- list.files(d, pattern = "\\.txt\\.gz$", full.names = TRUE)
fs <- fs[grepl("PBMC_CTRL_DMSO", basename(fs)) | grepl("PBMC_IFN_DMSO", basename(fs))]
stopifnot(length(fs) == 4)
grp <- ifelse(grepl("PBMC_CTRL_DMSO", basename(fs)), "ctrl", "M1")
print(data.frame(file = basename(fs), group = grp))
L <- lapply(fs, function(f) { t <- read.delim(gzfile(f), check.names = FALSE); tapply(t$TPM, t[["Gene ID"]], max) })
ids <- Reduce(union, lapply(L, names))
m <- sapply(L, function(v) as.numeric(v[match(ids, names(v))])); rownames(m) <- ids; colnames(m) <- basename(fs)
m[is.na(m)] <- 0; stopifnot(ncol(m) == 4, nrow(m) > 50000)
rownames(m) <- ens2sym(rownames(m)); m <- dedupe(m)          # mapped by Ensembl ID (the files use old symbols such as IL8)
m <- m[rowSums(m >= 1) >= 2, ]                                 # same filter as GSE140235: TPM >= 1 in >= 2 of 4 samples
add("GSE154345", de_logexpr(log2(m + 1),   grp), "de")
add("GSE154345", de_logexpr(log2(m + 0.1), grp), "de_pc01")
saveRDS(de,  "de/de_all.rds"); saveRDS(dep, "de_pc01/de_all.rds")
cat("\nSaved. Expected readout log2FC (my check in Python, log2(TPM+0.1)): CXCL8 about 4.1, IL6 5.9, TNF 4.9, IL1B 6.9\n")
