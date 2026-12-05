# Lane compois, fix round 1: the cost of compois()'s CDF window. A
# right-censored compois() model on counts near 3000 (window 40 sqrt(q),
# about 2200 terms) and near 20 (the floor of 100 terms), both builds:
# tape build time, and the time of 20 objective and 20 gradient calls.
#   COMPOIS_ARM=before Rscript dev/compois-fix1-cost.R > dev/compois-out/fix1/cost-before.txt
#   COMPOIS_ARM=after  ... > dev/compois-out/fix1/cost-after.txt
source("C:/Users/adf44/source/r/frmtmb-wt-rel087/dev/rel087-kt/compois-compois-libs.R")
compois_header()
suppressPackageStartupMessages(library(frmtmb))
cat("KT header frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "brms", format(packageVersion("brms")), find.package("brms"), "\n")
set.seed(31)
for (m in c(20, 3000)) {
  n <- 400
  x <- rnorm(n)
  mu <- exp(log(m) + 0.1 * x)
  y <- vapply(mu, function(v) {
    k <- 0:(ceiling(v + 60 * sqrt(v / 0.5)) + 60)
    sample(k, 1, prob = exp(RTMB::dcompois2(k, v, 0.5, log = TRUE)))
  }, 0)
  d <- data.frame(x, y, cc = rep(c(0, 1), n / 2))
  t0 <- proc.time()
  ob <- frm(bf(y | cens(cc) ~ x), family = compois(), data = d,
            dry_run = "objective")$obj
  tb <- (proc.time() - t0)[["elapsed"]]
  p <- ob$par
  t1 <- proc.time()
  for (i in 1:20) ob$fn(p)
  tf <- (proc.time() - t1)[["elapsed"]]
  t2 <- proc.time()
  for (i in 1:20) ob$gr(p)
  tg <- (proc.time() - t2)[["elapsed"]]
  cat(sprintf(paste0("mean %g: %d censored rows, max q %d: tape %.2f s, ",
                     "20 fn %.2f s, 20 gr %.2f s, fn %.6f\n"),
              m, sum(d$cc == 1), max(d$y[d$cc == 1]), tb, tf, tg, ob$fn(p)))
}
