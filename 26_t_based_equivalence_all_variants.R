# 26_t_based_equivalence_all_variants.R
# Gene-level equivalence tests with a t distribution (Welch-Satterthwaite degrees of freedom) and with the normal approximation,
# for the main analysis and the sensitivity variants; margins, doubled THP-1 standard error, Table 2 and the readout genes.
# Run from the folder that contains results_tables/ and de/:
#   source("26_t_based_equivalence_all_variants.R", echo = FALSE)
# Outputs: de/26_variants_t_vs_normal.csv, de/26_main_details.txt

V <- list(
  "Main: 5 primary, 6 THP-1"                    = c("results_tables", "p5ext6_pc01re_"),
  "Without E-MTAB-5917"                         = c("results_tables", "s5_noEMTAB_pc01re_"),
  "GSE159112 + GSE234829 only"                  = c("results_tables", "s5_old2_pc01re_"),
  "Three added THP-1 only"                      = c("results_tables", "s5_new3_pc01re_"),
  "Without GSE201354"                           = c("de", "s5_noGSE201354_pc01re_"),
  "Without the three two-sample datasets"       = c("de", "s4_noTwoSample_pc01re_"),
  "Only the four time-matched THP-1 datasets"   = c("de", "s4_timeMatched_pc01re_"),
  "Pseudo-count 1"                              = c("results_tables", "s5_pc1_pc1re_"),
  "Fixed-effect THP-1"                          = c("results_tables", "s5_FE_pc01_"),
  "4 primary (without GSE154345)"               = c("results_tables", "s4_prim4_pc01re_"),
  "Core from four primary datasets (without GSE57614)" = c("results_tables", "s5_noGSE57614_pc01re_"))

bh <- function(p) p.adjust(p, "BH")
load_variant <- function(dir, pref) {
  cm <- read.csv(file.path(dir, paste0(pref, "contrast_equivalence.csv")), stringsAsFactors = FALSE)
  pm <- read.csv(file.path(dir, paste0(pref, "meta_primary_M1.csv")), stringsAsFactors = FALSE)[, c("gene", "k", "se")]
  tm <- read.csv(file.path(dir, paste0(pref, "meta_thp1_M1.csv")),    stringsAsFactors = FALSE)[, c("gene", "k", "se")]
  names(pm) <- c("gene", "k_prim", "s_prim"); names(tm) <- c("gene", "k_thp", "s_thp")
  m <- merge(merge(cm, pm, by = "gene"), tm, by = "gene")
  m <- m[!is.na(m$delta) & !is.na(m$se_diff), ]
  m$df <- (m$s_prim^2 + m$s_thp^2)^2 / (m$s_prim^4 / (m$k_prim - 1) + m$s_thp^4 / (m$k_thp - 1))
  m
}
tost <- function(delta, s, df, margin = 1, normal = FALSE) {
  cdf <- if (normal) function(x) pnorm(x) else function(x) pt(x, df)
  pe <- pmax(cdf((delta - margin) / s), cdf(-(delta + margin) / s)); px <- cdf(-(abs(delta) - margin) / s)
  list(eq = pe < 0.05, ex = px < 0.05, pe = pe, px = px)
}
count <- function(m, normal, margin = 1, s = m$se_diff, df = m$df) {
  r <- tost(m$delta, s, df, margin, normal)
  c(eq = sum(r$eq), ex = sum(r$ex), inc = nrow(m) - sum(r$eq) - sum(r$ex), eq_BH = sum(bh(r$pe) < 0.05), ex_BH = sum(bh(r$px) < 0.05))
}
out <- do.call(rbind, lapply(names(V), function(nm) {
  m <- load_variant(V[[nm]][1], V[[nm]][2]); c1 <- m[m$core %in% c(TRUE, "TRUE"), ]
  tn <- table(factor(c1$cls, levels = c("conserved", "weaker_in_THP1", "not_reproduced_in_THP1", "opposite")))
  t1 <- count(c1, FALSE); n1 <- count(c1, TRUE)
  data.frame(variant = nm, core_testable = nrow(c1), conserved = tn[[1]], weaker = tn[[2]], not_reproduced = tn[[3]], opposite = tn[[4]],
    eq_t = t1[["eq"]], exceeds_t = t1[["ex"]], inconclusive_t = t1[["inc"]], eq_BH_t = t1[["eq_BH"]], exceeds_BH_t = t1[["ex_BH"]],
    eq_normal = n1[["eq"]], exceeds_normal = n1[["ex"]], inconclusive_normal = n1[["inc"]], eq_BH_normal = n1[["eq_BH"]], exceeds_BH_normal = n1[["ex_BH"]],
    stringsAsFactors = FALSE)
}))
print(out, row.names = FALSE); write.csv(out, "de/26_variants_t_vs_normal.csv", row.names = FALSE)

m <- load_variant("results_tables", "p5ext6_pc01re_"); c1 <- m[m$core %in% c(TRUE, "TRUE"), ]
sink("de/26_main_details.txt")
cat("Main analysis, degrees of freedom: median", round(median(c1$df), 1), "range", round(min(c1$df), 1), "to", round(max(c1$df), 1), "\n")
r <- tost(c1$delta, c1$se_diff, c1$df); c1$status <- ifelse(r$eq, "equivalent", ifelse(r$ex, "exceeds", "inconclusive"))
cat("\nTable 2 (t distribution)\n"); print(table(c1$cls, c1$status))
cat("\nGenes with SE of the difference below 1/t:", sum(c1$se_diff < 1 / qt(0.95, c1$df)), "\n")
for (mg in c(0.5, 1, 1.5)) cat("margin", mg, " t:", count(c1, FALSE, mg)[1:3], " normal:", count(c1, TRUE, mg)[1:3], "\n")
s2 <- sqrt(c1$s_prim^2 + (2 * c1$s_thp)^2); d2 <- s2^4 / (c1$s_prim^4 / (c1$k_prim - 1) + (2 * c1$s_thp)^4 / (c1$k_thp - 1))
cat("doubled THP-1 SE  t:", count(c1, FALSE, 1, s2, d2)[1:3], " normal:", count(c1, TRUE, 1, s2, d2)[1:3], "\n")
sp <- m[m$cls == "THP1_specific", ]; cat("THP-1-specific genes:", nrow(sp), " exceeding the margin (t):", sum(tost(sp$delta, sp$se_diff, sp$df)$ex), "\n")
rg <- m[m$gene %in% c("CXCL8", "IL1B", "IL6", "TNF"), ]; tq <- qt(0.95, rg$df)
cat("\nReadout genes (90% CI, t)\n"); print(data.frame(gene = rg$gene, delta = round(rg$delta, 2), se = round(rg$se_diff, 2), df = round(rg$df, 2), lo = round(rg$delta - tq * rg$se_diff, 2), hi = round(rg$delta + tq * rg$se_diff, 2)))
rc <- read.csv("results_tables/p5ext6_pc01re_robust_core.csv", stringsAsFactors = FALSE); cr <- c1[c1$gene %in% rc$gene, ]
cat("\nRobust core: testable", nrow(cr), " t:", count(cr, FALSE)[1:2], " normal:", count(cr, TRUE)[1:2], "\n")
sink()
cat("Written: de/26_variants_t_vs_normal.csv and de/26_main_details.txt\n")
