# Lane aldglobal2, item 5 (backlog 6791): does a quantile_elf() fit
# depend on the units of the response, as gaussian fits did before their
# sigma started at the predictor's unit (R/autoscale.R
# predictor_unit_families)? y ~ x + (1 | g), 20 groups of 5, quantile
# 0.5 and 0.9, smoothing 1 (the advised value), with y in units 1, 1e3
# and 1e-3. The logLik of a fit on y * k is the fit on y's minus
# n log k when both reach the same maximum; "short" is more than 1e-4
# below the best of the three.
#   Rscript dev/aldglobal2-elfunits.R <base|lane> <seeds>
a <- commandArgs(TRUE)
lib_arg <- a[1]
seeds <- eval(parse(text = a[2]))
source("dev/aldglobal2-common.R")
n <- 100
res <- NULL
for (s in seeds) for (qq in c(0.5, 0.9)) {
  set.seed(20261205 + s)
  d <- data.frame(x = rnorm(n), g = factor(rep(1:20, each = 5)))
  d$y <- 1 + 0.5 * d$x + rnorm(20, 0, 0.7)[as.integer(d$g)] + rnorm(n)
  lls <- c()
  for (k in c(1, 1e3, 1e-3)) {
    dk <- d
    dk$y <- d$y * k
    r <- cap(frm(bf(y ~ x + (1 | g), quantile = qq),
                 family = quantile_elf(smoothing = 1), data = dk))
    f <- r$v
    ll <- if (inherits(f, "error")) NA_real_ else
      as.numeric(logLik(f)) + n * log(k)
    lls <- c(lls, ll)
    res <- rbind(res, data.frame(seed = s, q = qq, k = k, ll = ll,
                                 code = if (inherits(f, "error")) NA else
                                   f$opt$convergence,
                                 warn = paste(unique(sub("^frmtmb_", "",
                                                         r$wc)),
                                              collapse = ",")))
  }
  cat(sprintf("seed %2d q %.1f | ll(1) %.6f  ll(1e3) %+.2e  ll(1e-3) %+.2e\n",
              s, qq, lls[1], lls[2] - lls[1], lls[3] - lls[1]))
}
res$best <- ave(res$ll, res$seed, res$q, FUN = function(v) max(v, na.rm = TRUE))
res$short <- res$best - res$ll > 1e-4
for (k in c(1, 1e3, 1e-3)) {
  r <- res[res$k == k, ]
  cat(sprintf("SUMMARY units %g: n %d | short > 1e-4: %d | max short %.3e | code != 0: %d | warned %d\n",
              k, nrow(r), sum(r$short, na.rm = TRUE),
              max(r$best - r$ll, na.rm = TRUE), sum(r$code != 0, na.rm = TRUE),
              sum(nzchar(r$warn))))
}
cat("DONE\n")
