# 20c_sensitivity_two_sample_datasets.R
# Two further sensitivity analyses, run through script 23 (5 primary + 6 THP-1 datasets) with one change at a time:
#   (a) without GSE201354 (THP-1; two samples per arm; 0 h control)
#   (b) without all three datasets that have two samples per arm:
#       primary GSE154345 and THP-1 GSE140235 and GSE201354
# It then summarises these two variants and the main analysis with the definitions used in the manuscript:
#   equivalent       two one-sided tests, margin +-1 log2, both P < 0.05  (equivalently |delta| + 1.645 * SE < 1)
#   exceeds margin   one-sided test of |delta| <= 1 rejected at 5%        (equivalently |delta| - 1.645 * SE > 1)
#   inconclusive     neither
#   "after BH"       Benjamini-Hochberg adjustment of the one-sided P values across the testable core genes
# NOTE: the column eq_class written by script 23 uses a different rule for "different" (FDR < 0.05 and |delta| >= 1,
# test against zero) and does not give the "exceeds margin" counts of the manuscript; use the summary written here.
#
# Run from the working folder that contains 23_pipeline_5primary_6thp1.R, de/ and de_pc01/:
#   source("20c_sensitivity_two_sample_datasets.R", echo = FALSE)
# Outputs: de/s5_noGSE201354_pc01re_*.csv, de/s4_noTwoSample_pc01re_*.csv and de/20c_summary.csv.

stopifnot(file.exists("23_pipeline_5primary_6thp1.R"), file.exists("de/de_all.rds"))
base  <- readLines("23_pipeline_5primary_6thp1.R")
THP6  <- c("GSE159112","GSE234829","E-MTAB-5917","GSE273627","GSE140235","GSE201354")
PRIM5 <- c("GSE61298","GSE57614","GSE162698","GSE157182","GSE154345")
q <- function(v) paste0("c(", paste0('"', v, '"', collapse = ", "), ")")

mk <- function(prefix, prim_vec, thp_vec) {          # generated copy of script 23 with another output prefix and dataset sets
  x <- base
  if (!any(grepl('paste0("p5ext6_"', x, fixed = TRUE))) stop("prefix pattern not found")
  x <- sub('paste0("p5ext6_"', paste0('paste0("', prefix, '"'), x, fixed = TRUE)
  i <- grep("^prim <- c\\(", x); if (length(i) != 1) stop("prim line not found"); x[i] <- paste0("prim <- ", q(prim_vec))
  j <- grep("^thp  <- c\\(", x); if (length(j) != 1) stop("thp line not found");  x[j] <- paste0("thp  <- ", q(thp_vec))
  f <- paste0("20c_", prefix, "pipeline.R"); writeLines(x, f); f
}

runs <- list(
  list(prefix = "s5_noGSE201354_", prim = PRIM5,                       thp = setdiff(THP6, "GSE201354")),
  list(prefix = "s4_noTwoSample_", prim = setdiff(PRIM5, "GSE154345"), thp = setdiff(THP6, c("GSE140235", "GSE201354")))
)
for (r in runs) {
  cat("\n=== ", r$prefix, " ===\n")
  f <- mk(r$prefix, r$prim, r$thp)
  tryCatch(sys.source(f, envir = new.env()), error = function(e) cat("FAILED:", r$prefix, conditionMessage(e), "\n"))
}

# ---- summary with the manuscript definitions ----
summarise <- function(label, file) {
  if (!file.exists(file)) return(NULL)
  cm <- read.csv(file, stringsAsFactors = FALSE)
  k  <- cm[cm$core %in% c(TRUE, "TRUE") & !is.na(cm$delta) & !is.na(cm$se_diff), ]
  p_eq <- pmax(pnorm((k$delta - 1) / k$se_diff), pnorm(-(k$delta + 1) / k$se_diff))   # TOST P (margin 1 log2)
  p_ex <- pnorm(-(abs(k$delta) - 1) / k$se_diff)                                        # P of the test |delta| <= 1
  eq <- p_eq < 0.05; ex <- p_ex < 0.05
  n <- nrow(k); tn <- table(factor(k$cls, levels = c("conserved","weaker_in_THP1","not_reproduced_in_THP1","opposite")))
  data.frame(variant = label, core_testable = n,
    conserved = tn[[1]], conserved_pct = round(100 * tn[[1]] / n, 1), weaker = tn[[2]], not_reproduced = tn[[3]], opposite = tn[[4]],
    conserved_or_weaker_pct = round(100 * (tn[[1]] + tn[[2]]) / n, 1),
    equivalent = sum(eq), equivalent_pct = round(100 * mean(eq), 1), equivalent_after_BH = sum(p.adjust(p_eq, "BH") < 0.05),
    exceeds_margin = sum(ex), exceeds_after_BH = sum(p.adjust(p_ex, "BH") < 0.05),
    TNF_class = k$cls[k$gene == "TNF"][1], stringsAsFactors = FALSE)
}
S <- rbind(
  summarise("Main: 5 primary, 6 THP-1",            "de/p5ext6_pc01re_contrast_equivalence.csv"),
  summarise("Without GSE201354",                   "de/s5_noGSE201354_pc01re_contrast_equivalence.csv"),
  summarise("Without the three two-sample datasets", "de/s4_noTwoSample_pc01re_contrast_equivalence.csv"))
print(S, row.names = FALSE)
write.csv(S, "de/20c_summary.csv", row.names = FALSE)
cat("\nCheck: the first row must give 1347 testable, 643 conserved, 211 equivalent (24 after BH), 152 exceeds (manuscript main analysis).\n")
