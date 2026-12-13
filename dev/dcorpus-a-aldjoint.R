# Scratch (lane dcorpus, helper a): asym_laplace() with both quantile ~ z
# and sigma ~ z on design E of dev/aldglobal2-common.R (seed 5000 + s):
# the fit against the best of a multi-start alternating maximization
# (alt_max() of that file) over a grid of quantile and scale starts.
#   bash dev/fitcorpus/rscript.sh dev/dcorpus-a-aldjoint.R <seeds>
a <- commandArgs(TRUE)
seeds <- eval(parse(text = a[1]))
source("dev/fitcorpus/lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
src <- readLines("dev/aldglobal2-common.R")
eval(parse(text = src[grep("^ald_ll <- ", src):length(src)]))
for (s in seeds) {
  d <- make_E(s)
  t0 <- proc.time()[[3]]
  cap <- fc_capture(frm(bf(y ~ x, quantile ~ z, sigma ~ z),
                        family = asym_laplace(), data = d))
  t1 <- proc.time()[[3]] - t0
  fit <- cap$value
  ll <- as.numeric(logLik(fit))
  X <- cbind(1, d$x)
  Z <- cbind(1, d$z)
  best <- -Inf
  t0 <- proc.time()[[3]]
  for (q0 in c(0.1, 0.3, 0.5, 0.7, 0.9)) for (ql in c(-1, 0, 1)) {
    for (sl in c(-1, 0, 1)) {
      r <- tryCatch(alt_max(d$y, X, Z, Z, c(0, sl), c(qlogis(q0), ql)),
                    error = function(e) list(ll = -Inf))
      best <- max(best, r$ll)
    }
  }
  t2 <- proc.time()[[3]] - t0
  cat(sprintf(paste("seed %d: fit ll %.6f code %d (%.1f s) | alt_max best",
                    "of 45 %.6f (%.1f s) | short %.4f | %s\n"),
              s, ll, fit$opt$convergence, t1, best, t2, best - ll,
              paste(unique(cap$wcls), collapse = ";")))
}
