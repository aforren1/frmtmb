# Re-review R1: test-ordbeta.R "cutpoints run off ... any rounding",
# draw 19, which lost every fitted() SE after the R1 change: se_null,
# its marks, and the pieces of jc_nonest_null()'s run-off test.
# Usage: Rscript dev/runoff-r1d.R [lib] [k]
a <- commandArgs(trailingOnly = TRUE)
lib1 <- if (length(a) && nzchar(a[1]) && a[1] != "-") a[1] else "C:/Users/adf44/source/r/wt-runoff-lib"
kk <- if (length(a) >= 2) as.integer(a[2]) else 19L
.libPaths(c(lib1, "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), "RTMB",
    format(packageVersion("RTMB")), "brms", format(packageVersion("brms")),
    "lib:", find.package("frmtmb"), "\n")
ns <- asNamespace("frmtmb")
ob_data <- function(seed, n = 600, ngrp = 0, xi = -2, kappa = 3.5) {
  set.seed(seed)
  x <- rnorm(n)
  g <- factor(if (ngrp > 0) rep(seq_len(ngrp), length.out = n) else 1)
  u <- if (ngrp > 0) rnorm(ngrp, 0, 0.5)[g] else 0
  mu <- stats::plogis(0.2 + 0.7 * x + u)
  phi <- exp(1.8 + 0.4 * x)
  m <- stats::qlogis(mu)
  p0 <- stats::plogis(xi - m)
  p1 <- 1 - stats::plogis(xi + kappa - m)
  v <- runif(n)
  y <- ifelse(v < p0, 0, ifelse(v >= 1 - p1, 1,
              stats::rbeta(n, mu * phi, (1 - mu) * phi)))
  data.frame(y = y, x = x, g = g)
}
d0 <- ob_data(1, n = 300, xi = -7, kappa = 9)
d0$g <- factor(rep(c("a", "b", "c"), length.out = 300))
d <- d0
d$x <- d0$x * (1 + 2e-15 * kk)
fit <- suppressWarnings(frm(bf(y ~ x, xi ~ g), family = ordbeta(), data = d))
s <- ns$sdr_of(fit)
cat("draw", kk, "level", fit$cert$level, "reasons", names(fit$cert$reasons), "\n")
print(s$se_lost); print(signif(s$se_null, 4)); print(s$se_null_flat$cols)
print(signif(fit$cache$se_runoff_null, 4))
print(signif(diag(s$cov_fixed_prop), 4))
ft <- suppressWarnings(fitted(fit))
cat("fitted NaN", sum(!is.finite(ft[, "Est.Error"])), "\n")
