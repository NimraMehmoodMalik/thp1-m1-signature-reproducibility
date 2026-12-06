# 20d_time_matched_thp1_and_t_based_equivalence.R
# (1) Sensitivity analysis without both THP-1 datasets whose control and M1 arms are not time-matched
#     (E-MTAB-5917: control 3 days, M1 1 day; GSE201354: control 0 h, M1 24 h); four time-matched THP-1 datasets remain.
# (2) Gene-level equivalence tests repeated with a t distribution instead of the normal distribution.
#     Degrees of freedom: Welch-Satterthwaite combination of (k - 1) of the primary and (k - 1) of the THP-1 meta-analysis,
#     with the standard errors of the pooled estimates.
# Run from the folder that contains 23_pipeline_5primary_6thp1.R, de/, de_pc01/ and results_tables/:
#   source("20d_time_matched_thp1_and_t_based_equivalence.R", echo = FALSE)
# Outputs: de/s4_timeMatched_pc01re_*.csv and de/20d_summary.csv.

stopifnot(file.exists("23_pipeline_5primary_6thp1.R"), file.exists("de/de_all.rds"))
base  <- readLines("23_pipeline_5primary_6thp1.R")
THP6  <- c("GSE159112","GSE234829","E-MTAB-5917","GSE273627","GSE140235","GSE201354")
PRIM5 <- c("GSE61298","GSE57614","GSE162698","GSE157182","GSE154345")
q <- function(v) paste0("c(", paste0('"', v, '"', collapse = ", "), ")")

mk <- function(prefix, prim_vec, thp_vec) {
  x <- base
  if (!any(grepl('paste0("p5ext6_"', x, fixed = TRUE))) stop("prefix pattern not found")
  x <- sub('paste0("p5ext6_"', paste0('paste0("', prefix, '"'), x, fixed = TRUE)
  i <- grep("^prim <- c\\(", x); if (length(i) != 1) stop("prim line not found"); x[i] <- paste0("prim <- ", q(prim_vec))
  j <- grep("^thp  <- c\\(", x); if (length(j) != 1) stop("thp line not found");  x[j] <- paste0("thp  <- ", q(thp_vec))
  f <- paste0("20d_", prefix, "pipeline.R"); writeLines(x, f); f
}

f <- mk("s4_timeMatched_", PRIM5, setdiff(THP6, c("E-MTAB-5917", "GSE201354")))
cat("\n=== s4_timeMatched_ ===\n")
tryCatch(sys.source(f, envir = new.env()), error = function(e) cat("FAILED:", conditionMessage(e), "\n"))

summarise <- function(label, contrast_file, prim_file, thp_file) {
  if (!all(file.exists(c(contrast_file, prim_file, thp_file)))) { cat("missing files for", label, "\n"); return(NULL) }
  cm <- read.csv(contrast_file, stringsAsFactors = FALSE)
  pm <- read.csv(prim_file, stringsAsFactors = FALSE)[, c("gene", "k", "se")]; names(pm)[2:3] <- c("k_prim", "s_prim")
  tm <- read.csv(thp_file,  stringsAsFactors = FALSE)[, c("gene", "k", "se")]; names(tm)[2:3] <- c("k_thp",  "s_thp")
  k  <- cm[cm$core %in% c(TRUE, "TRUE") & !is.na(cm$delta) & !is.na(cm$se_diff), ]
  k  <- merge(merge(k, pm, by = "gene"), tm, by = "gene")
  d  <- k$delta; s <- k$se_diff; n <- nrow(k)
  tn <- table(factor(k$cls, levels = c("conserved","weaker_in_THP1","not_reproduced_in_THP1","opposite")))
  df <- (k$s_prim^2 + k$s_thp^2)^2 / (k$s_prim^4 / (k$k_prim - 1) + k$s_thp^4 / (k$k_thp - 1))
  one <- function(cdf) {
    p_eq <- pmax(cdf((d - 1) / s), cdf(-(d + 1) / s)); p_ex <- cdf(-(abs(d) - 1) / s)
    c(eq = sum(p_eq < 0.05), ex = sum(p_ex < 0.05), eq_bh = sum(p.adjust(p_eq, "BH") < 0.05), ex_bh = sum(p.adjust(p_ex, "BH") < 0.05))
  }
  z <- one(pnorm); tt <- one(function(x) pt(x, df))
  data.frame(variant = label, core_testable = n, conserved = tn[[1]], conserved_pct = round(100 * tn[[1]] / n, 1),
    conserved_or_weaker_pct = round(100 * (tn[[1]] + tn[[2]]) / n, 1),
    eq_normal = z[["eq"]], eq_normal_BH = z[["eq_bh"]], exceeds_normal = z[["ex"]], exceeds_normal_BH = z[["ex_bh"]],
    eq_t = tt[["eq"]], eq_t_BH = tt[["eq_bh"]], exceeds_t = tt[["ex"]], exceeds_t_BH = tt[["ex_bh"]],
    median_df = round(median(df), 1), stringsAsFactors = FALSE)
}
S <- rbind(
  summarise("Main: 5 primary, 6 THP-1", "results_tables/p5ext6_pc01re_contrast_equivalence.csv",
            "results_tables/p5ext6_pc01re_meta_primary_M1.csv", "results_tables/p5ext6_pc01re_meta_thp1_M1.csv"),
  summarise("Four time-matched THP-1 datasets", "de/s4_timeMatched_pc01re_contrast_equivalence.csv",
            "de/s4_timeMatched_pc01re_meta_primary_M1.csv", "de/s4_timeMatched_pc01re_meta_thp1_M1.csv"))
print(S, row.names = FALSE)
write.csv(S, "de/20d_summary.csv", row.names = FALSE)
cat("\nCheck: the first row must give 1347 testable, 643 conserved, eq_normal 211 (24 after BH), exceeds_normal 152 (21 after BH).\n")
