# Lane certlow item 6: test-se-limit.R's poisson `y ~ x` with two counts
# delta apart at x = 15 (a finite maximum along a ray level to 1e-6).
# Per delta and ulp draw of x: the level, the reasons, the flat test's
# reading (coords, ratio), the standard-error check's tier, its smallest
# scaled eigenvalue and lost reasons, and the two SEs.
# Usage: Rscript dev/certlow-p6.R <before|after> [ndraw]
source("dev/certlow-head.R")
a <- commandArgs(trailingOnly = TRUE)
ndraw <- if (length(a) >= 2) as.integer(a[[2]]) else 20L
tab <- list()
for (delta in c(1e-3, 1e-4, 1e-5)) {
  x0 <- c(seq(0, 10, length.out = 30), 15 - delta, 15)
  for (k in seq_len(ndraw) - 1L) {
    dp <- data.frame(x = x0 * (1 + 2e-15 * k), y = c(rep(0L, 30), 1L, 1L))
    fit <- suppressWarnings(suppressMessages(
      frm(y ~ x, family = poisson(), data = dp)))
    fl <- fit$cert$evidence$flat
    an <- fit$cache$se_fit_an %||% fit$cache$se_analysis
    ev <- an$ev
    lost <- ns$sdr_of(fit)$se_lost
    se <- sqrt(diag(suppressWarnings(vcov(fit))))
    tab[[length(tab) + 1L]] <- data.frame(delta = delta, k = k,
                                          level = fit$cert$level)
    cat(sprintf("delta %g k %2d level %-12s [%s] flat %s %s %.3g | SE tier %s min ev %.3g lost [%s] | SE %s\n",
                delta, k, fit$cert$level,
                paste(names(fit$cert$reasons), collapse = ";"),
                isTRUE(fl$flat), fl$coords %||% NA, fl$ratio %||% NA,
                an$tier %||% NA,
                if (length(ev)) min(ev) / max(abs(ev)) else NA,
                paste(paste0(names(lost), "=", lost), collapse = ","),
                paste(signif(se, 3), collapse = " ")))
  }
}
tab <- do.call(rbind, tab)
print(table(tab$delta, tab$level))
cat("P6 DONE\n")
