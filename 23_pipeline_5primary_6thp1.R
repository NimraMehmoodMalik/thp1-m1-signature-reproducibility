# =====================================================================
# 23_pipeline_5primary_6thp1.R
# Main analysis: five datasets of primary human macrophages and six THP-1 datasets. Run after scripts 15 and 22.
#   1) random-effects meta-analysis of the primary datasets (DerSimonian-Laird tau2, modified Hartung-Knapp standard error;
#      significance from the signed Stouffer combination of the per-dataset P values) and the core M1 signature
#   2) leave-one-dataset-out validation of the core
#   3) THP-1 meta-analysis (genes present in at least 2 of the 6 datasets)
#   4) classification of the core genes (conserved, weaker, not reproduced, opposite) and THP-1-specific genes; readout genes
#   5) GSE181851 (THP-1, LPS alone) as a directional check
#   6) direct contrast between systems and equivalence test (TOST, margin +-1 log2)
# Input : de/de_all.rds and de_pc01/de_all.rds (logFC and SE per dataset)
# Output: de/<PFX>*.csv and de/<PFX>thp1_vs_primary.png (PFX = "p5ext6_pc01re_" for the reported analysis)
# Set USE_PC01 <- FALSE for the pseudo-count 1 variant; outputs of variants get a different prefix.
# Base R only.
# =====================================================================
USE_PC01 <- TRUE
THP1_MODEL <- "RE"   # "RE": random-effects THP-1 meta-analysis (main analysis; the THP-1 datasets are very heterogeneous, median I2 ~ 97%); "FE": fixed-effect model (sensitivity analysis)
PFX <- paste0("p5ext6_", if (USE_PC01) "pc01" else "pc1", if (THP1_MODEL == "RE") "re" else "", "_")
# =====================================================================
options(stringsAsFactors = FALSE, width = 200)
de <- readRDS("de/de_all.rds")
if (USE_PC01) { pc <- readRDS("de_pc01/de_all.rds"); for (n in names(pc)) de[[n]] <- pc[[n]]
  cat("Replaced", length(pc), "entries with the pseudo-count 0.1 versions\n") }
prim <- c("GSE61298", "GSE57614", "GSE162698", "GSE157182", "GSE154345")   # 5 datasets of primary human macrophages
thp  <- c("GSE159112", "GSE234829", "E-MTAB-5917", "GSE273627", "GSE140235", "GSE201354")   # 6 THP-1 datasets
rd   <- c("CXCL8", "IL6", "TNF", "IL1B")
key  <- function(g) paste0(g, "|M1-ctrl")
stopifnot(all(key(c(prim, thp)) %in% names(de)))
for (n in names(de)) {                       # older annotations call CXCL8 "IL8"
  g <- de[[n]]$gene
  if ("IL8" %in% g && !"CXCL8" %in% g) { de[[n]]$gene[g == "IL8"] <- "CXCL8"; cat("renamed IL8 -> CXCL8 in", n, "\n") }
}

# ---- one-gene meta (vectorised over genes below) ----------------------
meta_one <- function(y, s, model) {
  ok <- is.finite(y) & is.finite(s) & s > 0; y <- y[ok]; s <- s[ok]; k <- length(y)
  out <- c(beta = NA, se = NA, p = NA, tau2 = NA, I2 = NA, k = k, npos = sum(y > 0), nneg = sum(y < 0))
  if (k < 2) return(out)
  w <- 1 / s^2; mu <- sum(w * y) / sum(w); Q <- sum(w * (y - mu)^2)
  if (model == "FE") {
    out[c("beta", "se")] <- c(mu, sqrt(1 / sum(w))); out["p"] <- 2 * pnorm(-abs(mu / sqrt(1 / sum(w))))
    out["tau2"] <- 0
  } else {
    C <- sum(w) - sum(w^2) / sum(w); tau2 <- max(0, (Q - (k - 1)) / C)
    ws <- 1 / (s^2 + tau2); b <- sum(ws * y) / sum(ws)
    qhk <- sum(ws * (y - b)^2) / (k - 1)
    se <- sqrt(1 / sum(ws)) * sqrt(max(1, qhk))            # modified Hartung-Knapp
    out[c("beta", "se")] <- c(b, se); out["p"] <- 2 * pt(-abs(b / se), df = k - 1); out["tau2"] <- tau2
  }
  out["I2"] <- if (Q > 0) max(0, (Q - (k - 1)) / Q) * 100 else 0
  out
}
run_meta <- function(dsets, min_k, model) {
  genes <- Reduce(union, lapply(dsets, function(d) de[[key(d)]]$gene))
  Y <- sapply(dsets, function(d) { t <- de[[key(d)]]; t$logFC[match(genes, t$gene)] })
  S <- sapply(dsets, function(d) { t <- de[[key(d)]]; t$SE[match(genes, t$gene)] })
  rownames(Y) <- rownames(S) <- genes
  keep <- rowSums(is.finite(Y) & is.finite(S)) >= min_k; Y <- Y[keep, , drop = FALSE]; S <- S[keep, , drop = FALSE]
  P <- sapply(dsets, function(d) { t <- de[[key(d)]]; t$P[match(rownames(Y), t$gene)] })
  res <- t(vapply(seq_len(nrow(Y)), function(i) meta_one(Y[i, ], S[i, ], model), numeric(8)))
  res <- data.frame(gene = rownames(Y), res)
  res$FDR_hk <- p.adjust(res$p, "BH")                      # kept for reference only (see note below)
  # Significance = signed Stouffer combination of the per-dataset limma P-values.
  # (Hartung-Knapp with k = 4-5 has only 3-4 df, so 13k tests can never reach FDR<0.05; beta is still the RE estimate.)
  Z <- sign(Y) * qnorm(pmax(P, 1e-300) / 2, lower.tail = FALSE)
  nn <- rowSums(is.finite(Z)); zs <- rowSums(Z, na.rm = TRUE) / sqrt(nn)
  res$p_stouffer <- 2 * pnorm(-abs(zs)); res$FDR <- p.adjust(res$p_stouffer, "BH")
  res$n_sig <- rowSums(P < 0.05, na.rm = TRUE)              # datasets with nominal P<0.05
  res$concordant <- res$npos == res$k | res$nneg == res$k
  cbind(res, setNames(as.data.frame(Y), paste0("lfc_", dsets)))
}
is_core <- function(m, thr = 1)       # Stouffer FDR<0.05, |RE log2FC|>=1, same direction everywhere, nominally sig in >= k-1 datasets
  !is.na(m$FDR) & m$FDR < 0.05 & abs(m$beta) >= thr & m$concordant & m$n_sig >= pmax(2, m$k - 1)

# ---- 1) primary meta --------------------------------------------------
mp <- run_meta(prim, length(prim) - 1, "RE")            # gene must be present in >= 4 of 5 datasets (k-1)
mp$core <- is_core(mp)
write.csv(mp, paste0("de/", PFX, "meta_primary_M1.csv"), row.names = FALSE)
cat("\n=== PRIMARY META (M1 vs ctrl) ===\n")
cat("genes tested:", nrow(mp), "| FDR<0.05:", sum(mp$FDR < 0.05, na.rm = TRUE),
    "| CORE (FDR<0.05, |log2FC|>=1, same direction in all datasets):", sum(mp$core),
    " (up", sum(mp$core & mp$beta > 0), "/ down", sum(mp$core & mp$beta < 0), ")\n")
cat("median I2 among core genes:", round(median(mp$I2[mp$core], na.rm = TRUE), 1), "%\n")

# ---- 2) leave-one-dataset-out ----------------------------------------
loo <- do.call(rbind, lapply(prim, function(h) {
  others <- setdiff(prim, h); m <- run_meta(others, length(others) - 1, "RE"); m$core <- is_core(m)
  hd <- de[[key(h)]]; j <- merge(m, hd[, c("gene", "logFC", "P", "FDR")], by = "gene", suffixes = c("", ".h"))
  cj <- j[j$core, ]
  data.frame(held_out = h, core_in_others = sum(m$core), core_testable_in_held_out = nrow(cj),
             spearman_all = round(cor(j$beta, j$logFC, method = "spearman"), 3),
             sign_concordance_core = round(mean(sign(cj$beta) == sign(cj$logFC)), 3),
             pct_core_sig_same_sign = round(100 * mean(sign(cj$beta) == sign(cj$logFC) & cj$P < 0.05), 1))
}))
write.csv(loo, paste0("de/", PFX, "loo_summary.csv"), row.names = FALSE)
cat("\n=== LEAVE-ONE-DATASET-OUT (core from four datasets, tested in the fifth) ===\n"); print(loo, row.names = FALSE)

# ---- 3) THP-1 meta ----------------------------------------------------
mt <- run_meta(thp, 2, THP1_MODEL); write.csv(mt, paste0("de/", PFX, "meta_thp1_M1.csv"), row.names = FALSE)   # unchanged rule: gene present in >= 2 of 6 THP-1 datasets
cat("\n=== THP-1 META (", THP1_MODEL, ", k=6) ===  genes:", nrow(mt), "| FDR<0.05:", sum(mt$FDR < 0.05), "\n")

# ---- 4) conserved vs THP-1 specific ----------------------------------
cm <- merge(mp[, c("gene", "beta", "se", "p", "FDR", "I2", "core")],
            mt[, c("gene", "beta", "se", "p", "FDR", "n_sig", "concordant")], by = "gene", suffixes = c("_prim", "_thp"))
cm$cls <- "neither"
# THP-1 side: Stouffer FDR < 0.05, same direction in all datasets in which the gene was measured, and nominal P < 0.05 in at least 2 datasets
ts_any <- cm$FDR_thp < 0.05 & cm$concordant & cm$n_sig >= 2      # (these two columns come only from the THP-1 table, so no suffix)
ts_strong <- ts_any & abs(cm$beta_thp) >= 1
ps <- cm$core
same <- sign(cm$beta_prim) == sign(cm$beta_thp)
cm$cls[ps & ts_strong & same]            <- "conserved"
cm$cls[ps & ts_any & !ts_strong & same]  <- "weaker_in_THP1"
cm$cls[ps & !ts_any]                      <- "not_reproduced_in_THP1"
cm$cls[ps & ts_any & !same]              <- "opposite"
absent_prim <- cm$p_prim > 0.05 & abs(cm$beta_prim) < 0.5
cm$cls[!ps & ts_strong & absent_prim]    <- "THP1_specific"
cm$cls[!ps & ts_strong & !absent_prim]   <- "THP1_strong_primary_subthreshold"
write.csv(cm, paste0("de/", PFX, "conserved_vs_specific.csv"), row.names = FALSE)

cat("\n=== PRIMARY vs THP-1: universe =", nrow(cm), "genes ===\n")
cat("Spearman (meta log2FC):", round(cor(cm$beta_prim, cm$beta_thp, method = "spearman"), 3),
    "| slope THP1~primary:", round(coef(lm(beta_thp ~ beta_prim, cm))[2], 2), "\n")
print(table(cm$cls))
try({ ft <- fisher.test(table(ps, ts_strong & same))
cat("Fisher overlap (primary core vs THP-1 strong same-direction): OR =", round(ft$estimate, 1), " p =", signif(ft$p.value, 2), "\n") })
cat("Share of primary CORE genes that are conserved:", round(100 * mean(cm$cls[ps] == "conserved"), 1), "%  |",
    "conserved or weaker:", round(100 * mean(cm$cls[ps] %in% c("conserved", "weaker_in_THP1")), 1), "%\n")

# ---- readout genes ----------------------------------------------------
ro <- cm[cm$gene %in% rd, c("gene", "beta_prim", "FDR_prim", "I2", "beta_thp", "FDR_thp", "cls")]
ro$beta_prim <- round(ro$beta_prim, 2); ro$beta_thp <- round(ro$beta_thp, 2)
ro$FDR_prim <- signif(ro$FDR_prim, 2); ro$FDR_thp <- signif(ro$FDR_thp, 2); ro$I2 <- round(ro$I2)
miss <- setdiff(rd, ro$gene)
write.csv(ro, paste0("de/", PFX, "readout_classes.csv"), row.names = FALSE)
cat("\n=== READOUT GENES (assay markers) ===\n"); print(ro, row.names = FALSE)
if (length(miss)) cat("Not in both meta tables:", paste(miss, collapse = ", "), "\n")
cat("\nPer-dataset logFC of readouts in the primary meta table:\n")
print(round(mp[mp$gene %in% rd, c("gene", grep("^lfc_", names(mp), value = TRUE))][, -1], 2), digits = 3)

# ---- 5) GSE181851 (THP-1, LPS only) -----------------------------------
l <- de[["GSE181851|LPS-ctrl"]]; j <- merge(mp[, c("gene", "beta", "core")], l[, c("gene", "logFC", "P")], by = "gene")
cj <- j[j$core, ]
cat("\n=== GSE181851 (THP-1, LPS only) vs primary meta ===\n",
    "Spearman:", round(cor(j$beta, j$logFC, method = "spearman"), 3),
    "| sign concordance on primary core:", round(mean(sign(cj$beta) == sign(cj$logFC)), 3),
    "| core genes sig same sign (P<0.05):", round(100 * mean(sign(cj$beta) == sign(cj$logFC) & cj$P < 0.05), 1), "%\n")

# ---- plot -------------------------------------------------------------
cols <- c(conserved = "#1b9e77", weaker_in_THP1 = "#a6d854", not_reproduced_in_THP1 = "#d95f02",
          opposite = "#e7298a", THP1_specific = "#7570b3", THP1_strong_primary_subthreshold = "#c2b5e0", neither = "#d9d9d9")
png(paste0("de/", PFX, "thp1_vs_primary.png"), width = 1800, height = 1800, res = 250)
plot(cm$beta_prim, cm$beta_thp, pch = 16, cex = 0.4, col = cols[cm$cls], xlab = "Primary macrophages: meta log2FC (M1 vs ctrl)",
     ylab = "THP-1: meta log2FC (M1 vs ctrl)", main = "Primary vs THP-1 M1 response")
abline(h = 0, v = 0, lty = 3); abline(0, 1, lty = 2)
r <- cm[cm$gene %in% rd, ]; points(r$beta_prim, r$beta_thp, pch = 1, cex = 1.6, lwd = 2)
text(r$beta_prim, r$beta_thp, r$gene, pos = 3, cex = 0.8, font = 2)
legend("topleft", legend = names(cols), col = cols, pch = 16, cex = 0.55, bty = "n")
dev.off()
cat("\nDone. Files in: ", normalizePath("de"), "\n", sep = "")

# ---- 6) direct between-model contrast and equivalence test  ----------
cm$delta <- cm$beta_prim - cm$beta_thp; cm$se_diff <- sqrt(cm$se_prim^2 + cm$se_thp^2)
core_cls <- c("conserved", "weaker_in_THP1", "not_reproduced_in_THP1", "opposite")
iscore <- cm$cls %in% core_cls; nc <- sum(iscore)
cls3 <- function(d, margin, f = 1) {
  se_d <- sqrt(d$se_prim^2 + (f * d$se_thp)^2); delta <- d$beta_prim - d$beta_thp
  fdr <- p.adjust(2 * pnorm(-abs(delta / se_d)), "BH"); dsig <- fdr < 0.05 & abs(delta) >= 1
  ifelse(dsig, "different", ifelse((abs(delta) + 1.645 * se_d) < margin, "equivalent", "inconclusive"))
}
cm$eq_class <- cls3(cm, 1, 1)
summ <- do.call(rbind, lapply(c(0.5, 1, 1.5), function(m) do.call(rbind, lapply(c(1, 2), function(f) {
  k <- factor(cls3(cm, m, f)[iscore], levels = c("equivalent", "inconclusive", "different"))
  data.frame(margin_log2 = m, se_thp_factor = f, t(as.matrix(table(k))), pct_equivalent = round(100 * mean(k == "equivalent"), 1)) }))))
cat("\n=== EQUIVALENCE SUMMARY: primary core genes tested in THP-1 (n =", nc, ") ===\n"); print(summ, row.names = FALSE)
cat("\n=== Margin 1, f = 1, by threshold-based class ===\n"); print(table(old_class = cm$cls[iscore], eq_class = cm$eq_class[iscore]))
dsig <- cm$eq_class == "different"; eq0 <- (abs(cm$beta_prim) + 1.645 * cm$se_prim) < 0.5; sp <- cm$cls == "THP1_specific"
cat("\nTHP1_specific genes:", sum(sp), "| significantly different from primary:", sum(sp & dsig), "| primary effect equivalent to 0:", sum(sp & eq0),
    "| BOTH (strict THP-1-specific):", sum(sp & dsig & eq0), "\n")
r <- cm[cm$gene %in% rd, c("gene", "beta_prim", "beta_thp", "delta", "se_diff")]
r$CI90_low <- r$delta - 1.645 * r$se_diff; r$CI90_high <- r$delta + 1.645 * r$se_diff; r$eq_class <- cm$eq_class[cm$gene %in% rd]
r[, 2:7] <- signif(r[, 2:7], 3); cat("\n=== READOUTS: primary vs THP-1 (6 THP-1 datasets), difference with 90% CI ===\n"); print(r, row.names = FALSE)
cat("\nPer-dataset THP-1 log2FC of the readouts:\n")
print(round(mt[mt$gene %in% rd, c("gene", grep("^lfc_", names(mt), value = TRUE))][, -1], 2), digits = 3)
write.csv(cm, paste0("de/", PFX, "contrast_equivalence.csv"), row.names = FALSE)
cat("\nDone. Files in: ", normalizePath("de"), " (prefix ", PFX, ")\n", sep = "")
