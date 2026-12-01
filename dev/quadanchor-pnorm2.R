# Lane quadanchor, item 5285: which piece of the clamped log Phi moves
# the derivative inside [-1000, 1000]. Each variant against the plain
# RTMB::pnorm(log.p = TRUE): per-point equality of value and derivative.
#   Rscript dev/quadanchor-pnorm2.R
.libPaths(c("C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
library(RTMB)
cap <- 1000
vars <- list(
  plain = function(w) RTMB::pnorm(w, log.p = TRUE),
  e_only = function(w) {
    t <- w + cap
    d <- 0.5 * (t - abs(t))
    RTMB::pnorm(w - d, log.p = TRUE)
  },
  e_de = function(w) {
    t <- w + cap
    d <- 0.5 * (t - abs(t))
    e <- w - d
    RTMB::pnorm(e, log.p = TRUE) - d * e
  },
  full = function(w) {
    t <- w + cap
    d <- 0.5 * (t - abs(t))
    e <- w - d
    RTMB::pnorm(e, log.p = TRUE) - d * e - 0.5 * d * d - log1p(-d / cap)
  },
  # the probit's clamp form (R/links.R): e by subtraction from w
  probit = function(w) {
    e <- w + 0.5 * ((-cap - w) + abs(-cap - w))
    RTMB::pnorm(e, log.p = TRUE) + 0.5 * (e - w) * (w + e)
  },
  # the tail added on a separate branch whose derivative is a product
  # with a zero indicator
  ind = function(w) {
    t <- w + cap
    d <- 0.5 * (t - abs(t))
    e <- w - d
    RTMB::pnorm(e, log.p = TRUE) + d * (cap - 0.5 * d) - log1p(-d / cap)
  }
)
set.seed(1)
xs <- c(stats::runif(5000, -1000, 1000), stats::rnorm(5000, 0, 3))
tps <- lapply(vars, function(f) MakeTape(function(x) f(x), 0))
jps <- lapply(tps, function(t) t$jacfun())
v0 <- vapply(xs, tps$plain, 0)
d0 <- vapply(xs, jps$plain, 0)
for (nm in names(vars)) {
  v <- vapply(xs, tps[[nm]], 0)
  dv <- vapply(xs, jps[[nm]], 0)
  rel <- abs(dv - d0) / pmax(abs(d0), 1e-300)
  cat(sprintf("%-7s value equal %d of %d, derivative equal %d, max rel %.3e\n",
              nm, sum(v == v0), length(xs), sum(dv == d0), max(rel)))
  if (any(dv != d0)) {
    i <- which(dv != d0)[1:3]
    cat("   e.g. x", format(xs[i], digits = 6), "plain", format(d0[i]),
        "var", format(dv[i]), "\n")
  }
}
