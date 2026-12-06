# =====================================================================
# 24_remaining_analyses_p5.R  (five datasets of primary human macrophages, six THP-1 datasets)
# Run after scripts 15, 22, 23 and 20b, from the working folder that contains de/ and de_pc01/.
#   A) core without the two-colour array GSE57614 and its classes
#   B) benchmark against Chen et al. 2019 (full core and core without GSE57614)
#   C) dataset-level ranking (Spearman correlation with the primary core, core selected without the tested dataset)
#   D) cross-fitting for winner's curse: all 10 splits of the 5 primary datasets, both directions (20 runs)
#   E) over-representation of Hallmark and GO:BP sets in the gene classes (msigdbr)
#   F) within-set check for every Hallmark set (same direction, Spearman, share beyond +-1 log2)
#   G) export of the per-dataset results (logFC, SE, P, FDR) of all 12 datasets
# Input : de/chen2019_LPS_IFNg_vs_M0.csv, de/s5_noGSE57614_pc01re_meta_primary_M1.csv (from script 20b), outputs of script 23
# Output: de/p5ext6_pc01re_{robust_core,benchmark_chen,dataset_ranking,crossfit_runs,enrichment_<class>,hallmark_within_set}.csv and de/p5_all_datasets_long.csv
# =====================================================================
options(stringsAsFactors = FALSE, width = 200)
PFX <- "p5ext6_pc01re_"
stopifnot(file.exists(paste0("de/", PFX, "meta_primary_M1.csv")), file.exists("de/chen2019_LPS_IFNg_vs_M0.csv"),
          file.exists("de/s5_noGSE57614_pc01re_meta_primary_M1.csv"))
de <- readRDS("de/de_all.rds"); pc <- readRDS("de_pc01/de_all.rds"); for (n in names(pc)) de[[n]] <- pc[[n]]
for (n in names(de)) { g <- de[[n]]$gene; if ("IL8" %in% g && !"CXCL8" %in% g) de[[n]]$gene[g == "IL8"] <- "CXCL8" }
prim <- c("GSE61298", "GSE57614", "GSE162698", "GSE157182", "GSE154345")
thp  <- c("GSE159112", "GSE234829", "E-MTAB-5917", "GSE273627", "GSE140235", "GSE201354")
key  <- function(g) paste0(g, "|M1-ctrl")
mp <- read.csv(paste0("de/", PFX, "meta_primary_M1.csv"), check.names = FALSE)
mt <- read.csv(paste0("de/", PFX, "meta_thp1_M1.csv"), check.names = FALSE)
cm <- read.csv(paste0("de/", PFX, "conserved_vs_specific.csv"), check.names = FALSE)
ch <- read.csv("de/chen2019_LPS_IFNg_vs_M0.csv", check.names = FALSE)
core_cls <- c("conserved", "weaker_in_THP1", "not_reproduced_in_THP1", "opposite")

# ---- same meta-analysis functions as script 23 ------------------------------------------------
meta_one <- function(y, s, model) {
  ok <- is.finite(y) & is.finite(s) & s > 0; y <- y[ok]; s <- s[ok]; k <- length(y)
  out <- c(beta = NA, se = NA, p = NA, tau2 = NA, I2 = NA, k = k, npos = sum(y > 0), nneg = sum(y < 0))
  if (k < 2) return(out)
  w <- 1 / s^2; mu <- sum(w * y) / sum(w); Q <- sum(w * (y - mu)^2)
  C <- sum(w) - sum(w^2) / sum(w); tau2 <- max(0, (Q - (k - 1)) / C)
  ws <- 1 / (s^2 + tau2); b <- sum(ws * y) / sum(ws)
  qhk <- sum(ws * (y - b)^2) / (k - 1)
  se <- sqrt(1 / sum(ws)) * sqrt(max(1, qhk))
  out[c("beta", "se")] <- c(b, se); out["p"] <- 2 * pt(-abs(b / se), df = k - 1); out["tau2"] <- tau2
  out["I2"] <- if (Q > 0) max(0, (Q - (k - 1)) / Q) * 100 else 0
  out
}
run_meta <- function(dsets, min_k) {
  genes <- Reduce(union, lapply(dsets, function(d) de[[key(d)]]$gene))
  Y <- sapply(dsets, function(d) { t <- de[[key(d)]]; t$logFC[match(genes, t$gene)] })
  S <- sapply(dsets, function(d) { t <- de[[key(d)]]; t$SE[match(genes, t$gene)] })
  rownames(Y) <- rownames(S) <- genes
  keep <- rowSums(is.finite(Y) & is.finite(S)) >= min_k; Y <- Y[keep, , drop = FALSE]; S <- S[keep, , drop = FALSE]
  P <- sapply(dsets, function(d) { t <- de[[key(d)]]; t$P[match(rownames(Y), t$gene)] })
  res <- t(vapply(seq_len(nrow(Y)), function(i) meta_one(Y[i, ], S[i, ], "RE"), numeric(8)))
  res <- data.frame(gene = rownames(Y), res)
  Z <- sign(Y) * qnorm(pmax(P, 1e-300) / 2, lower.tail = FALSE)
  nn <- rowSums(is.finite(Z)); zs <- rowSums(Z, na.rm = TRUE) / sqrt(nn)
  res$p_stouffer <- 2 * pnorm(-abs(zs)); res$FDR <- p.adjust(res$p_stouffer, "BH")
  res$n_sig <- rowSums(P < 0.05, na.rm = TRUE)
  res$concordant <- res$npos == res$k | res$nneg == res$k
  res
}
is_core <- function(m, thr = 1) !is.na(m$FDR) & m$FDR < 0.05 & abs(m$beta) >= thr & m$concordant & m$n_sig >= pmax(2, m$k - 1)
# TOST on the difference between systems (same as in the manuscript)
tost <- function(ba, sa, bb, sb, margin = 1) {
  d <- ba - bb; se <- sqrt(sa^2 + sb^2)
  peq <- pmax(1 - pnorm((d + margin) / se), pnorm((d - margin) / se))
  ex <- (d - 1.645 * se) > margin | (d + 1.645 * se) < -margin
  ifelse(peq < 0.05, "equivalent", ifelse(ex, "exceeds_margin", "inconclusive"))
}
pct <- function(x, lv) round(100 * mean(x == lv), 1)

# ---- A) robust core ----------------------------------------------------------------------------
m4 <- read.csv("de/s5_noGSE57614_pc01re_meta_primary_M1.csv", check.names = FALSE)
robust <- intersect(mp$gene[mp$core], m4$gene[m4$core])
write.csv(data.frame(gene = robust), paste0("de/", PFX, "robust_core.csv"), row.names = FALSE)
cat("\n=== A) ROBUST CORE ===\nfull core:", sum(mp$core), "| core without GSE57614:", sum(m4$core), "| robust core (in both):", length(robust), "\n")
cm$robust <- cm$gene %in% robust
tab <- rbind(full_core = table(factor(cm$cls[cm$core], levels = core_cls)), robust_core = table(factor(cm$cls[cm$robust], levels = core_cls)))
print(tab); cat("% conserved: full", round(100 * tab[1, 1] / sum(tab[1, ]), 1), "| robust", round(100 * tab[2, 1] / sum(tab[2, ]), 1), "\n")
r1 <- cm[cm$robust & cm$cls %in% core_cls, ]
r1$tost <- tost(r1$beta_prim, r1$se_prim, r1$beta_thp, r1$se_thp)
cat("Robust core genes tested in THP-1:", nrow(r1), "\nequivalence classes (margin 1, per-gene, unadjusted):\n"); print(table(r1$tost)); print(round(100 * prop.table(table(r1$tost)), 1))

# ---- B) benchmark against Chen 2019 -------------------------------------------------------------
m <- merge(mp[, c("gene", "beta", "core")], ch[, c("Gene", "mu", "Z_pvalBH")], by.x = "gene", by.y = "Gene")
m$robust <- m$gene %in% robust; m$chen_sig <- m$Z_pvalBH < 0.05
bench <- function(sel, label) { d <- m[sel, ]
  data.frame(set = label, n_in_chen = nrow(d), same_direction_pct = round(100 * mean(sign(d$beta) == sign(d$mu)), 1),
             chen_sig_same_dir_pct = round(100 * mean(sign(d$beta) == sign(d$mu) & d$chen_sig), 1)) }
cat("\n=== B) BENCHMARK vs Chen 2019 ===\ngenes in both:", nrow(m), "| Spearman (all common genes):", round(cor(m$beta, m$mu, method = "spearman"), 3), "\n")
b <- rbind(bench(m$core, "full core"), bench(m$robust, "robust core")); print(b, row.names = FALSE)
ft <- fisher.test(table(core = m$core, chen_sig = m$chen_sig)); cat("Fisher OR (core vs Chen FDR<0.05):", round(ft$estimate, 1), " P =", signif(ft$p.value, 2), "\n")
write.csv(b, paste0("de/", PFX, "benchmark_chen.csv"), row.names = FALSE)

# ---- C) dataset-level ranking -------------------------------------------------------------------
ref_full <- setNames(mp$beta, mp$gene); rows <- list()
add_row <- function(name, type, ref, cg) {
  t <- de[[name]]; g <- intersect(intersect(cg, names(ref)), t$gene); x <- ref[g]; y <- t$logFC[match(g, t$gene)]
  ok <- is.finite(x) & is.finite(y); x <- x[ok]; y <- y[ok]
  rows[[length(rows) + 1]] <<- data.frame(dataset = sub("\\|.*", "", name), type = type, core_genes_tested = length(x),
    spearman = round(cor(x, y, method = "spearman"), 3), same_direction_pct = round(100 * mean(sign(x) == sign(y)), 1),
    slope = round(unname(coef(lm(y ~ x))[2]), 2))
}
for (p in prim) { o <- setdiff(prim, p); mo <- run_meta(o, length(o) - 1); mo$core <- is_core(mo)
  add_row(key(p), "primary (vs other 4)", setNames(mo$beta, mo$gene), mo$gene[mo$core]) }
core_genes <- mp$gene[mp$core]
for (t in thp) add_row(key(t), "THP-1 (vs primary meta)", ref_full, core_genes)
if ("GSE181851|LPS-ctrl" %in% names(de)) add_row("GSE181851|LPS-ctrl", "THP-1, LPS only (vs primary meta)", ref_full, core_genes)
rk <- do.call(rbind, rows); rk <- rk[order(-rk$spearman), ]
cat("\n=== C) DATASET-LEVEL RANKING ===\n"); print(rk, row.names = FALSE)
write.csv(rk, paste0("de/", PFX, "dataset_ranking.csv"), row.names = FALSE)

# ---- D) cross-fitting ----------------------------------------------------------------------------
cat("\n=== D) CROSS-FITTING (20 runs) ===\n")
thp_cols <- cm[, c("gene", "beta_thp", "se_thp", "FDR_thp", "n_sig", "concordant", "beta_prim", "se_prim")]
runs <- list(); splits <- combn(prim, 2, simplify = FALSE)
for (a in splits) { b3 <- setdiff(prim, a)
  for (dir in 1:2) {
    sel <- if (dir == 1) a else b3; est <- if (dir == 1) b3 else a
    ms <- run_meta(sel, 2); ms$core <- is_core(ms); me <- run_meta(est, 2)
    S <- data.frame(gene = ms$gene, b_sel = ms$beta, core_sel = ms$core); E <- data.frame(gene = me$gene, b_est = me$beta, se_est = me$se)
    J <- merge(merge(S, E, by = "gene"), thp_cols, by = "gene")
    J <- J[is.finite(J$b_est) & is.finite(J$se_est) & is.finite(J$beta_thp) & is.finite(J$se_thp) & is.finite(J$b_sel), ]
    J$t_cf <- tost(J$b_est, J$se_est, J$beta_thp, J$se_thp); J$t_naive <- tost(J$beta_prim, J$se_prim, J$beta_thp, J$se_thp)
    ts_any <- J$FDR_thp < 0.05 & J$concordant & J$n_sig >= 2
    J$cons_cf <- ts_any & abs(J$beta_thp) >= 1 & sign(J$b_est) == sign(J$beta_thp)
    J$cons_naive <- ts_any & abs(J$beta_thp) >= 1 & sign(J$beta_prim) == sign(J$beta_thp)
    K <- J[J$core_sel, ]
    runs[[length(runs) + 1]] <- data.frame(select_in = paste(sel, collapse = "+"), estimate_in = paste(est, collapse = "+"),
      n_core_selected = sum(ms$core), n_testable_in_THP1 = nrow(K),
      mean_abs_logFC_selection = round(mean(abs(K$b_sel)), 2), mean_logFC_estimation_same_sign = round(mean(sign(K$b_sel) * K$b_est), 2),
      pct_same_direction_estimation = round(100 * mean(sign(K$b_sel) == sign(K$b_est)), 1),
      conserved_pct_naive = round(100 * mean(K$cons_naive), 1), conserved_pct_crossfit = round(100 * mean(K$cons_cf), 1),
      equiv_pct_naive = pct(K$t_naive, "equivalent"), exceeds_pct_naive = pct(K$t_naive, "exceeds_margin"),
      equiv_pct_crossfit = pct(K$t_cf, "equivalent"), exceeds_pct_crossfit = pct(K$t_cf, "exceeds_margin"))
  } }
runs <- do.call(rbind, runs); write.csv(runs, paste0("de/", PFX, "crossfit_runs.csv"), row.names = FALSE)
num <- sapply(runs, is.numeric)
print(data.frame(measure = names(runs)[num], mean = round(colMeans(runs[, num]), 1), min = round(apply(runs[, num], 2, min), 1), max = round(apply(runs[, num], 2, max), 1)), row.names = FALSE)

# ---- E) enrichment ---------------------------------------------------------------------------------
if (!requireNamespace("msigdbr", quietly = TRUE)) install.packages("msigdbr")
suppressPackageStartupMessages(library(msigdbr))
get_sets <- function(coll, sub = NULL) {
  r <- try(if (is.null(sub)) msigdbr(species = "Homo sapiens", collection = coll)
           else msigdbr(species = "Homo sapiens", collection = coll, subcollection = sub), silent = TRUE)
  if (inherits(r, "try-error")) r <- if (is.null(sub)) msigdbr(species = "Homo sapiens", category = coll)
                                     else msigdbr(species = "Homo sapiens", category = coll, subcategory = sub)
  split(r$gene_symbol, r$gs_name)
}
hall <- get_sets("H"); sets <- c(hall, get_sets("C5", "GO:BP"))
universe <- cm$gene; sets <- lapply(sets, function(s) intersect(s, universe)); sets <- sets[lengths(sets) >= 10 & lengths(sets) <= 500]
ora <- function(genes_in) { genes_in <- intersect(genes_in, universe); N <- length(universe); n <- length(genes_in)
  res <- do.call(rbind, lapply(names(sets), function(s) { K <- length(sets[[s]]); k <- length(intersect(genes_in, sets[[s]]))
    data.frame(set = s, size = K, overlap = k, p = phyper(k - 1, K, N - K, n, lower.tail = FALSE)) }))
  res$FDR <- p.adjust(res$p, "BH"); res$fold <- round((res$overlap / n) / (res$size / N), 2); res[order(res$p), ] }
groups <- list(conserved = cm$gene[cm$cls == "conserved"], weaker_in_THP1 = cm$gene[cm$cls == "weaker_in_THP1"],
               not_reproduced_or_opposite = cm$gene[cm$cls %in% c("not_reproduced_in_THP1", "opposite")],
               THP1_specific = cm$gene[cm$cls %in% c("THP1_specific", "THP1_strong_primary_subthreshold")])
for (g in names(groups)) { r <- ora(groups[[g]]); write.csv(r, sprintf("de/%senrichment_%s.csv", PFX, g), row.names = FALSE)
  cat(sprintf("\n=== E) %s (n=%d genes): top 8 sets ===\n", g, length(groups[[g]])))
  top <- head(r, 8); top$FDR <- signif(top$FDR, 2); print(top[, c("set", "size", "overlap", "fold", "FDR")], row.names = FALSE) }

# ---- F) within-set check for every Hallmark set -------------------------------------------------------
both <- merge(mp[, c("gene", "beta")], mt[, c("gene", "beta")], by = "gene", suffixes = c("_p", "_t"))
ws <- do.call(rbind, lapply(names(hall), function(s) { d <- both[both$gene %in% hall[[s]], ]
  data.frame(gs_name = s, n_genes = nrow(d), pct_same_direction = round(100 * mean(sign(d$beta_p) == sign(d$beta_t)), 1),
             spearman = round(cor(d$beta_p, d$beta_t, method = "spearman"), 2), pct_diff_beyond_1 = round(100 * mean(abs(d$beta_p - d$beta_t) > 1), 1)) }))
write.csv(ws, paste0("de/", PFX, "hallmark_within_set.csv"), row.names = FALSE)
cat("\n=== F) WITHIN-SET CHECK (selected sets) ===\n")
print(ws[ws$gs_name %in% c("HALLMARK_INTERFERON_GAMMA_RESPONSE", "HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_TNFA_SIGNALING_VIA_NFKB", "HALLMARK_INFLAMMATORY_RESPONSE"), ], row.names = FALSE)

# ---- G) export per-dataset results ---------------------------------------------------------------------
ex <- do.call(rbind, lapply(c(prim, thp, "GSE181851"), function(d) {
  t <- de[[if (d == "GSE181851") "GSE181851|LPS-ctrl" else key(d)]]
  data.frame(dataset = d, gene = t$gene, logFC = t$logFC, SE = t$SE, P = t$P, FDR = p.adjust(t$P, "BH")) }))
write.csv(ex, "de/p5_all_datasets_long.csv", row.names = FALSE)
cat("\nExported", nrow(ex), "rows to de/p5_all_datasets_long.csv\nDone. Files in: ", normalizePath("de"), "\n", sep = "")
