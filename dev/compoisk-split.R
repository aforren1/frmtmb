# Lane compoisk, fix round: what one objective of the per-row build
# costs, split. The com_poisson plain model of dev/compoisk-cost.R
# (seed 31, n 400, nu 0.5) at mean 20 and 3000:
#  (a) the objective at a new point each time: callbacks, cache and sums;
#  (b) the objective at the same point again: every node a cache hit, so
#      callbacks and cache lookups only;
#  (c) cmp_row() on the same 400 rows in a plain R loop: the sums alone,
#      with cmp_row()'s own per-row R work;
#  (e) the batched engine this round replaced (dev/compoisk-engine-v1.R)
#      on the rows of (c), one call;
#  (d) cmp_row() on 400 rows of one term each (lo = hi, nu 1e4 puts all
#      mass on one count): cmp_row()'s fixed per-row work.
# Each the mean of enough repetitions to run past 2 s.
#   Rscript dev/compoisk-split.R > dev/compoisk-out/split.txt
source("C:/Users/adf44/source/r/frmtmb-wt-compoisk/dev/compoisk-libs.R")
compoisk_header()
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
old <- new.env(parent = ns)
sys.source(file.path(compoisk_wt, "dev/compoisk-engine-v1.R"), old)
per <- function(f) {
  k <- 0
  t0 <- proc.time()[["elapsed"]]
  repeat {
    f(k)
    k <- k + 1
    el <- proc.time()[["elapsed"]] - t0
    if (el > 2) break
  }
  el / k
}
draw <- function(mu, nu) vapply(mu, function(v) {
  k <- 0:(ceiling(v + 60 * sqrt((v + 1) / nu)) + 60)
  lw <- nu * (k * log(v) - lgamma(k + 1))
  sample(k, 1, prob = exp(lw - max(lw)))
}, 0)
set.seed(31)
n <- 400
for (m in c(20, 3000)) {
  x <- rnorm(n)
  g <- factor(rep(1:20, length.out = n))
  re <- rnorm(20, 0, 0.2)
  y <- draw(exp(log(m) + 0.1 * x + re[g]), 0.5)
  d <- data.frame(x, y)
  ob <- frm(bf(y ~ x), family = "com_poisson", data = d,
            dry_run = "objective")$obj
  p <- ob$par
  a <- per(function(k) ob$fn(p * (1 + 1e-9 * (k + 1))))
  ob$fn(p)
  b <- per(function(k) ob$fn(p))
  # the rows at the generating parameters, as representative inputs
  s <- 0.5
  ll <- s * (log(m) + 0.1 * x)
  c1 <- per(function(k) for (i in seq_len(n)) ns$cmp_row(ll[i], s, y[i], y[i], 0, 1L))
  d1 <- per(function(k) for (i in seq_len(n)) ns$cmp_row(1e4 * log(3), 1e4, 3, 3, 0, 1L))
  e1 <- per(function(k) old$cmp_sums(ll, rep(s, n), y, y, rep(0, n), 1L))
  cat(sprintf(paste0("mean %g, %d rows: (a) new point %.1f ms; (b) cache hits %.1f ms; ",
                     "(c) sums in a loop %.1f ms; (d) one-term rows %.1f ms; ",
                     "(e) batched engine %.1f ms\n"),
              m, n, 1e3 * a, 1e3 * b, 1e3 * c1, 1e3 * d1, 1e3 * e1))
}
