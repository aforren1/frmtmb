# Third short check of lane nlpole: loose60 seeds 504, 515 and 517, the
# exact profile (a and sigma in closed form) on a dense grid over each
# piece, data less the named rows, then optimize() around the best point.
# Pure R; pieces and rows from nlpole-short3-exact.log.
prof <- function(x, y, b) {
  vapply(b, function(bb) {
    z <- 1 / (x + bb); a <- sum(y * z) / sum(z^2); n <- length(y)
    -n / 2 * (log(2 * pi * sum((y - a * z)^2) / n) + 1)
  }, 1)
}
setwd("C:/Users/adf44/source/r/frmtmb-wt-nlpole")
source("dev/reviews/nlpole-review-common.R")
for (h in seq(0.2, 1.6, by = 0.02)) {
  set.seed(13)
  x <- runif(2000, 0, 4)
  x <- x[abs(x - 2) > h][seq_len(60)]
  hs <- ns$nl_pole_holes(sort(unique(-x)))
  if (!is.null(hs) && any(hs[, "lo"] < -2 & hs[, "hi"] > -2)) break
}
x0 <- x
cases <- list(
  list(s = 504, rows = c(15, 36), kp = c(-2.237452, -1.692435),
       bp = c(-0.043733, Inf)),
  list(s = 515, rows = 3, kp = c(-2.237452, -1.692435),
       bp = c(-0.043733, Inf)),
  list(s = 517, rows = 3, kp = c(-2.237452, -1.692435),
       bp = c(-0.043733, Inf)))
best_in <- function(x, y, p) {
  lo <- p[1]; hi <- if (is.finite(p[2])) p[2] else 1e4
  e <- 1e-9 * max(1, abs(lo))
  b <- unique(c(seq(lo + e, min(hi, lo + 50) - e, length.out = 2e5),
                lo + 10^seq(-9, log10(hi - lo) - 1e-9, length.out = 2e4)))
  b <- b[b > lo & b < hi]
  v <- prof(x, y, b); k <- which.max(v)
  o <- optimize(function(t) prof(x, y, t),
                c(b[max(1, k - 1)], b[min(length(b), k + 1)]),
                maximum = TRUE, tol = 1e-13)
  c(max(v[k], o$objective), b[k])
}
cat("x check: first rows", signif(x0[1:3], 6), "\n")
for (cs in cases) {
  set.seed(cs$s)
  y <- 0.2 / (x0 - 2) + rnorm(60, 0, 2)
  keep <- setdiff(1:60, cs$rows)
  k1 <- best_in(x0[keep], y[keep], cs$kp)
  k0 <- best_in(x0[keep], y[keep], cs$bp)
  cat(sprintf("GRID %d rows %s | kept piece max %.5f at %.6f | beaten piece max %.5f at %.6g | lead %.5f\n",
              cs$s, paste(cs$rows, collapse = ","), k1[1], k1[2], k0[1],
              k0[2], k1[1] - k0[1]))
}
cat("DONE\n")
