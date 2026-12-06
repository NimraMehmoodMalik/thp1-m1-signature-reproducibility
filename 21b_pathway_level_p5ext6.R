# 21b_pathway_level_p5ext6.R
# Pathway-level comparison of the two systems with dataset as the unit of replication (5 primary vs 6 THP-1 datasets).
# Input : de/p5ext6_pc01re_meta_primary_M1.csv and de/p5ext6_pc01re_meta_thp1_M1.csv (from script 23); packages msigdbr, dplyr.
# Usage : define p and t (paths to the two files above), then source this file.
#   p <- "de/p5ext6_pc01re_meta_primary_M1.csv"; t <- "de/p5ext6_pc01re_meta_thp1_M1.csv"
# Output: results/meta_p5ext6/
suppressMessages({library(msigdbr); library(dplyr)})
stopifnot(exists("p"), exists("t"), file.exists(p), file.exists(t))
mp <- read.csv(p, check.names = FALSE); mt <- read.csv(t, check.names = FALSE)
pc <- grep("^lfc_", names(mp), value = TRUE); tc <- grep("^lfc_", names(mt), value = TRUE)
cat("primary datasets:", pc, "\nTHP-1 datasets:", tc, "\n")
hm <- tryCatch(msigdbr(species = "Homo sapiens", collection = "H"),
               error = function(e) msigdbr(species = "Homo sapiens", category = "H"))
sets <- split(hm$gene_symbol, hm$gs_name)
setmean <- function(tab, cols, genes) sapply(cols, function(cn) mean(tab[[cn]][tab$gene %in% genes], na.rm = TRUE))
sc <- do.call(rbind, lapply(names(sets), function(s) {
  data.frame(gs_name = s, dataset = c(pc, tc),
             system = c(rep("primary", length(pc)), rep("THP1", length(tc))),
             mean_lfc = c(setmean(mp, pc, sets[[s]]), setmean(mt, tc, sets[[s]])),
             n_genes = c(rep(sum(sets[[s]] %in% mp$gene), length(pc)), rep(sum(sets[[s]] %in% mt$gene), length(tc))))
}))
eq <- do.call(rbind, lapply(split(sc, sc$gs_name), function(z) {
  a <- z$mean_lfc[z$system == "primary"]; b <- z$mean_lfc[z$system == "THP1"]
  tt <- t.test(a, b, conf.level = 0.90)   # Welch
  data.frame(gs_name = z$gs_name[1], mean_primary = mean(a), mean_THP1 = mean(b),
             diff = mean(a) - mean(b), ci90_low = tt$conf.int[1], ci90_high = tt$conf.int[2],
             equivalent_pm1 = tt$conf.int[1] > -1 & tt$conf.int[2] < 1)
}))
dir.create("results/meta_p5ext6", showWarnings = FALSE)
write.csv(sc, "results/meta_p5ext6/pathway_scores_p5ext6.csv", row.names = FALSE)
write.csv(eq, "results/meta_p5ext6/pathway_equivalence_p5ext6.csv", row.names = FALSE)
print(eq[eq$gs_name %in% c("HALLMARK_INTERFERON_GAMMA_RESPONSE","HALLMARK_INTERFERON_ALPHA_RESPONSE",
                           "HALLMARK_TNFA_SIGNALING_VIA_NFKB","HALLMARK_INFLAMMATORY_RESPONSE"), ], row.names = FALSE)
cat("\nsets equivalent at +-1:", sum(eq$equivalent_pm1), "of", nrow(eq), "\n")
shell.exec(normalizePath("results/meta_p5ext6"))
