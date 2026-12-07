# 28_pathway_common_genes.R
# Hallmark gene-set comparison of the two systems restricted to genes measured in all 11 datasets
# (5 primary and 6 THP-1), with dataset as the unit of replication. Complements script 21b, which
# averaged over the genes available in each system.
# Input : results_tables/p5ext6_pc01re_meta_primary_M1.csv and ..._meta_thp1_M1.csv; package msigdbr.
# Output: results_tables/28_pathway_common_genes.csv
# Usage : setwd() to the repository folder, then source("28_pathway_common_genes.R")
suppressMessages(library(msigdbr))
d <- "results_tables/p5ext6_pc01re_"
mp <- read.csv(paste0(d, "meta_primary_M1.csv"), check.names = FALSE, stringsAsFactors = FALSE)
mt <- read.csv(paste0(d, "meta_thp1_M1.csv"),    check.names = FALSE, stringsAsFactors = FALSE)
pc <- grep("^lfc_", names(mp), value = TRUE); tc <- grep("^lfc_", names(mt), value = TRUE)
cat("primary datasets:", length(pc), "| THP-1 datasets:", length(tc), "\n")

L <- merge(mp[, c("gene", pc)], mt[, c("gene", tc)], by = "gene")
L <- L[complete.cases(L), ]
common <- L$gene
cat("genes measured in all", length(pc) + length(tc), "datasets:", length(common), "\n")

hm <- tryCatch(msigdbr(species = "Homo sapiens", collection = "H"),
               error = function(e) msigdbr(species = "Homo sapiens", category = "H"))
sets <- split(hm$gene_symbol, hm$gs_name)

res <- do.call(rbind, lapply(names(sets), function(s) {
  g <- intersect(sets[[s]], common)
  if (length(g) < 5) return(NULL)                      # too few common genes to summarise
  X <- L[L$gene %in% g, ]
  a <- colMeans(X[, pc, drop = FALSE]); b <- colMeans(X[, tc, drop = FALSE])
  ci <- t.test(a, b, conf.level = 0.90)$conf.int        # Welch 90% CI of the difference
  p_low <- t.test(a, b, mu = -1, alternative = "greater")$p.value   # H0: difference <= -1
  p_up  <- t.test(a, b, mu =  1, alternative = "less")$p.value      # H0: difference >= +1
  data.frame(gs_name = s, n_set = length(sets[[s]]), n_common = length(g),
             mean_primary = mean(a), mean_THP1 = mean(b), diff = mean(a) - mean(b),
             ci90_low = ci[1], ci90_high = ci[2], p_equivalence = max(p_low, p_up),
             equivalent_pm1 = ci[1] > -1 & ci[2] < 1)
}))
# per-dataset set means (used for the heat map in Figure 6)
sc <- do.call(rbind, lapply(res$gs_name, function(s) {
  X <- L[L$gene %in% intersect(sets[[s]], common), ]
  data.frame(gs_name = s, dataset = sub("^lfc_", "", c(pc, tc)),
             system = rep(c("primary", "THP1"), c(length(pc), length(tc))),
             mean_lfc = colMeans(X[, c(pc, tc), drop = FALSE]))
}))
write.csv(sc, "results_tables/28_pathway_set_scores.csv", row.names = FALSE)
res$FDR_equivalence <- p.adjust(res$p_equivalence, "BH")
res$equivalent_after_BH <- res$FDR_equivalence < 0.05
write.csv(res, "results_tables/28_pathway_common_genes.csv", row.names = FALSE)

cat("\nSets analysed:", nrow(res), "| genes per set (common): median", median(res$n_common),
    "range", min(res$n_common), "to", max(res$n_common), "\n")
cat("Equivalent at +-1 (90% CI):", sum(res$equivalent_pm1), "of", nrow(res),
    "| after BH on the TOST P values:", sum(res$equivalent_after_BH), "\n")
key <- c("HALLMARK_INFLAMMATORY_RESPONSE", "HALLMARK_INTERFERON_ALPHA_RESPONSE",
         "HALLMARK_INTERFERON_GAMMA_RESPONSE", "HALLMARK_TNFA_SIGNALING_VIA_NFKB")
print(res[res$gs_name %in% key, c("gs_name", "n_set", "n_common", "mean_primary", "mean_THP1",
                                  "diff", "ci90_low", "ci90_high", "equivalent_pm1", "FDR_equivalence")],
      row.names = FALSE)
cat("\nSets not equivalent at +-1:\n"); print(res$gs_name[!res$equivalent_pm1])
