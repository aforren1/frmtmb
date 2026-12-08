# The alias test's assertions on every rounding: y * (1 + 2e-15 * k),
# k = 0..20, seeds 1..8, ML. Per draw: whether the SE check lost the
# split, the SE through (1 | g) alone (NaN with one warning on every draw:
# the alias is exact), and the both-term SE (finite, no warning). "silent"
# counts the draws whose (1 | g) SE is finite with no warning.
#   Rscript dev/silent3-alias-perturb.R
.libPaths(c("C:/Users/adf44/source/r/wt-silent3-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "frmtmb",
    format(packageVersion("frmtmb")), "\n")
nlost <- function(expr) {
  n <- 0L
  v <- withCallingHandlers(expr, frmtmb_se_lost_prediction = function(w) {
    n <<- n + 1L
    invokeRestart("muffleWarning")
  }, warning = function(w) {
    if (grepl("Standard errors are not available", conditionMessage(w),
              fixed = TRUE)) invokeRestart("muffleWarning")
  })
  list(v = v, n = n)
}
bad <- 0L
silent_n <- 0L
tot <- 0L
lost_n <- 0L
for (seed in 1:8) {
  set.seed(seed)
  n <- 300L
  d <- data.frame(x = stats::rnorm(n), g = factor(rep(1:30, length.out = n)))
  d$g2 <- factor(paste0("h", d$g))
  y0 <- 1 + 0.5 * d$x + stats::rnorm(30L, 0, 0.7)[d$g] +
    stats::rnorm(n, 0, 0.5)
  for (k in 0:20) {
    d$y <- y0 * (1 + 2e-15 * k)
    fit <- nlost(frm(y ~ x + (1 | g) + (1 | g2), data = d))$v
    lost <- length(frmtmb:::sdr_of(fit)$se_lost) > 0L
    one <- nlost(fitted(fit, newdata = d[1:4, ], re_formula = ~ (1 | g)))
    both <- nlost(fitted(fit, newdata = d[1:4, ]))
    se1 <- one$v[, "Est.Error"]
    se2 <- both$v[, "Est.Error"]
    ok <- all(is.finite(se2)) && both$n == 0L && all(is.nan(se1)) &&
      one$n == 1L
    silent_n <- silent_n + (any(is.finite(se1)) && one$n == 0L)
    tot <- tot + 1L
    lost_n <- lost_n + lost
    if (!ok) {
      bad <- bad + 1L
      cat(sprintf("BAD seed %d k %d lost %s se1 %s se2 %s n %d %d\n", seed,
                  k, lost, paste(format(se1, digits = 4), collapse = " "),
                  paste(format(se2, digits = 4), collapse = " "), one$n,
                  both$n))
    }
  }
  cat(sprintf("seed %d done: lost so far %d of %d\n", seed, lost_n, tot))
}
cat(sprintf("PERTURB draws %d lost %d silent %d bad %d\n", tot, lost_n,
            silent_n, bad))
