# 20b_sensitivity_variants_p5.R
# Sensitivity analyses: runs script 23 (5 primary + 6 THP-1 datasets) with one change at a time:
#   without E-MTAB-5917; first two THP-1 datasets only; three added THP-1 datasets only; pseudo-count 1;
#   fixed-effect THP-1 model; four primary datasets (without GSE154345); core without GSE57614.
# Run from the working folder that contains 23_pipeline_5primary_6thp1.R, de/ and de_pc01/:
#   source("20b_sensitivity_variants_p5.R", echo = FALSE)
# Each variant is written to a script file 20b_<prefix>pipeline.R (generated copy of script 23) and run.
# Outputs: de/<prefix>pc01re_*.csv (pseudo-count 1 variant: <prefix>pc1re_*; fixed-effect variant: <prefix>pc01_*). Existing files are not overwritten.

stopifnot(file.exists("23_pipeline_5primary_6thp1.R"), file.exists("de/de_all.rds"))
base <- readLines("23_pipeline_5primary_6thp1.R")
THP6  <- c("GSE159112","GSE234829","E-MTAB-5917","GSE273627","GSE140235","GSE201354")
PRIM5 <- c("GSE61298","GSE57614","GSE162698","GSE157182","GSE154345")
q <- function(v) paste0("c(", paste0('"', v, '"', collapse = ", "), ")")

mk <- function(prefix, prim_vec, thp_vec, pc01 = NULL, model = NULL) {
  x <- base
  # 1. output prefix
  if (!any(grepl('paste0("p5ext6_"', x, fixed = TRUE))) stop("prefix pattern not found")
  x <- sub('paste0("p5ext6_"', paste0('paste0("', prefix, '"'), x, fixed = TRUE)
  # 2. primary and THP-1 dataset sets
  i <- grep("^prim <- c\\(", x); if (length(i) != 1) stop("prim line not found")
  x[i] <- paste0("prim <- ", q(prim_vec))
  j <- grep("^thp  <- c\\(", x); if (length(j) != 1) stop("thp line not found")
  x[j] <- paste0("thp  <- ", q(thp_vec))
  # 3. optional pseudo-count switch and THP-1 model
  if (!is.null(pc01)) x <- sub("USE_PC01 <- (TRUE|FALSE)", paste0("USE_PC01 <- ", pc01), x)
  if (!is.null(model)) x <- sub('THP1_MODEL <- "(RE|FE)"', paste0('THP1_MODEL <- "', model, '"'), x)
  f <- paste0("20b_", prefix, "pipeline.R"); writeLines(x, f); f
}

runs <- list(
  list(prefix = "s5_noEMTAB_",  prim = PRIM5, thp = setdiff(THP6, "E-MTAB-5917")),
  list(prefix = "s5_old2_",     prim = PRIM5, thp = c("GSE159112","GSE234829")),
  list(prefix = "s5_new3_",     prim = PRIM5, thp = c("GSE273627","GSE140235","GSE201354")),
  list(prefix = "s5_pc1_",      prim = PRIM5, thp = THP6, pc01 = "FALSE"),
  list(prefix = "s5_FE_",       prim = PRIM5, thp = THP6, model = "FE"),
  list(prefix = "s4_prim4_",    prim = setdiff(PRIM5, "GSE154345"), thp = THP6),
  list(prefix = "s5_noGSE57614_", prim = setdiff(PRIM5, "GSE57614"), thp = THP6)
)
for (r in runs) {
  cat("\n=== ", r$prefix, " ===\n")
  f <- mk(r$prefix, r$prim, r$thp, r$pc01, r$model)
  env <- new.env()
  tryCatch(sys.source(f, envir = env), error = function(e) cat("FAILED:", r$prefix, conditionMessage(e), "\n"))
}
cat("\nDone. In de/ look for files starting with s5_noEMTAB_, s5_old2_, s5_new3_, s5_pc1_, s5_FE_, s4_prim4_, s5_noGSE57614_.\n")
