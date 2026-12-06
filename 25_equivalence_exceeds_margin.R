x <- read.csv("results_tables/p5ext6_pc01re_contrast_equivalence.csv", stringsAsFactors = FALSE)
x <- x[x$core & !is.na(x$delta) & !is.na(x$se_diff), ]
equivalent <- (abs(x$delta) + 1.645 * x$se_diff) < 1
exceeds <- (abs(x$delta) - 1.645 * x$se_diff) > 1
p_eq <- pmax(pnorm((x$delta - 1) / x$se_diff), pnorm(-(x$delta + 1) / x$se_diff))
p_ex <- pnorm(-(abs(x$delta) - 1) / x$se_diff)
cat("Testable core genes:", nrow(x), "\n")
cat("Equivalent (unadjusted):", sum(equivalent), "\n")
cat("Exceeds margin (unadjusted):", sum(exceeds), "\n")
cat("Inconclusive (unadjusted):", nrow(x) - sum(equivalent) - sum(exceeds), "\n")
cat("Equivalent after BH:", sum(p.adjust(p_eq, "BH") < 0.05), "\n")
cat("Exceeds margin after BH:", sum(p.adjust(p_ex, "BH") < 0.05), "\n")
