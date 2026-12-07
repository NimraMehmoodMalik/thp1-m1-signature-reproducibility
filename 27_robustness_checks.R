# 27_robustness_checks.R
# Robustness checks on the main (t-based) analysis, from the shipped result tables.
#  A) exceeds-margin test with the exact two-sided P
#  B) core defined with the Hartung-Knapp FDR
#  C) conserved share by number of THP-1 datasets in which a gene was measured
#  D) putative THP-1-specific genes: primary Stouffer FDR
# Usage: setwd() to the repository folder, then source("27_robustness_checks.R")
d <- "results_tables/p5ext6_pc01re_"
cm <- read.csv(paste0(d, "contrast_equivalence.csv"), stringsAsFactors = FALSE)
pm <- read.csv(paste0(d, "meta_primary_M1.csv"), stringsAsFactors = FALSE)
tm <- read.csv(paste0(d, "meta_thp1_M1.csv"), stringsAsFactors = FALSE)

m <- merge(cm, setNames(pm[, c("gene", "k")], c("gene", "k_prim")), by = "gene")
m <- merge(m, setNames(tm[, c("gene", "k")], c("gene", "k_thp")), by = "gene")
m$df <- (m$se_prim^2 + m$se_thp^2)^2 / (m$se_prim^4 / (m$k_prim - 1) + m$se_thp^4 / (m$k_thp - 1))
core <- m[m$core %in% c(TRUE, "TRUE"), ]

# A) exceeds-margin: one-tail (used in the main tables) versus exact two-sided P
a <- abs(core$delta)
p_one <- pt(-(a - 1) / core$se_diff, core$df)
p_two <- p_one + pt(-(a + 1) / core$se_diff, core$df)
cat("A) core genes:", nrow(core), "| exceeds, one-tail:", sum(p_one < 0.05),
    "| exact two-sided:", sum(p_two < 0.05),
    "| after BH (two-sided):", sum(p.adjust(p_two, "BH") < 0.05), "\n")

# B) core defined with the Hartung-Knapp FDR
cc <- pm[pm$core %in% c(TRUE, "TRUE"), ]
hk <- cc$gene[!is.na(cc$FDR_hk) & cc$FDR_hk < 0.05]
cat("B) HK-FDR core:", length(hk), "genes (all in main core)\n")
x <- cm[cm$gene %in% hk & cm$core %in% c(TRUE, "TRUE"), ]
cat("   testable in THP-1:", nrow(x), "\n"); print(table(x$cls))
cat("   conserved share (%):", round(100 * mean(x$cls == "conserved"), 1), "\n")

# C) conserved share by number of THP-1 datasets with the gene measured
core$all6 <- core$k_thp == 6
print(table(all6 = core$all6, class = core$cls))
for (g in c(TRUE, FALSE)) { z <- core[core$all6 == g, ]
  cat("C) measured in all 6:", g, "| n =", nrow(z), "| conserved =", sum(z$cls == "conserved"),
      "(", round(100 * mean(z$cls == "conserved"), 1), "%)\n") }

# D) putative THP-1-specific genes
s <- cm[cm$cls == "THP1_specific", ]
cat("D) putative THP-1-specific:", nrow(s), "| primary Stouffer FDR < 0.05:", sum(s$FDR_prim < 0.05), "\n")
