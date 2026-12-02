# Lane smallsilent, item 6062: the cost of ad_min_far() in
# log1p_ratio() on the GEV's own tape, without a fit around it: the
# summed log density of 2000 rows taped with the old clamp and with the
# new one in ONE process, value + jacobian timed in interleaved blocks
# of at least 1.2 s, minimum over 7 rounds, with a CONTROL tape (a
# second new one). A first run also printed each tape to count its
# operations; that print did not end, and the run was stopped there.
#   Rscript dev/smallsilent-perf3.R
.libPaths(c("C:/Users/adf44/source/r/wt-smallsilent-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(RTMB); library(frmtmb)})
cat("lib:", dirname(find.package("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
new_min <- get("ad_min_far", ns)
old_pos <- function(u) 0.5 * (u + abs(u))
old_min <- function(x, m) x - old_pos(x - m)
fam <- gen_extreme_value()
set.seed(4)
n <- 2000
x <- rnorm(n)
y <- 1 + 0.3 * x + ((-log(runif(n)))^(-0.2) - 1) / 0.2
mk <- function() {
  RTMB::MakeTape(function(p) {
    mu <- p[1] + p[2] * x
    sum(fam$lpdf(y, list(mu = mu, sigma = exp(p[3]), xi = expm1(p[4]),
                         .eta_sigma = p[3], .eta_xi = p[4]), list()))
  }, c(1, 0.3, 0, log1p(0.2)))
}
utils::assignInNamespace("ad_min_far", old_min, "frmtmb")
to <- mk()
utils::assignInNamespace("ad_min_far", new_min, "frmtmb")
tn <- mk()
tc <- mk()
p <- c(1, 0.3, 0, log1p(0.2))
cat(sprintf("values old %.12g new %.12g\n", to(p), tn(p)))
blk <- function(tp) {
  k <- 0L
  t0 <- proc.time()[["elapsed"]]
  repeat {
    for (i in 1:20) {
      tp(p)
      tp$jacobian(p)
    }
    k <- k + 20L
    el <- proc.time()[["elapsed"]] - t0
    if (el >= 1.2) break
  }
  el / k
}
a <- b <- cc <- numeric(7)
for (r in 1:7) {
  a[r] <- blk(to)
  b[r] <- blk(tn)
  cc[r] <- blk(tc)
}
cat(sprintf(paste("PERF3 value+jacobian per call: old %.3f ms new %.3f ms",
                  "control %.3f ms; new/old %.3f control/new %.3f\n"),
            1e3 * min(a), 1e3 * min(b), 1e3 * min(cc), min(b) / min(a),
            min(cc) / min(b)))
cat("done\n")
