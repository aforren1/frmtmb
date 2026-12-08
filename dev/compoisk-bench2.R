# Lane compoisk, fix round: the cost of the callbacks alone. A tape of
# 400 one-row ADjoint nodes whose f is the identity, evaluated at a new
# point each time (value, and value plus gradient), against the same
# tape of 400 plain exp() terms.
source("C:/Users/adf44/source/r/frmtmb-wt-compoisk/dev/compoisk-libs.R")
compoisk_header()
library(RTMB)
per <- function(f) {
  k <- 0
  t0 <- proc.time()[["elapsed"]]
  repeat { f(k); k <- k + 1; el <- proc.time()[["elapsed"]] - t0; if (el > 2) break }
  el / k
}
id <- ADjoint(function(x) x[1], function(x, y, dy) c(dy, 0 * x[2]), name = "id")
n <- 400
for (way in c("adjoint", "plain")) {
  F <- MakeTape(function(u) {
    out <- vector("list", n)
    for (i in seq_len(n)) out[[i]] <- if (way == "adjoint") id(c(u[i], i)) else exp(u[i])
    sum(do.call(c, out))
  }, rep(0.1, n))
  G <- F$jacfun()
  a <- per(function(k) F(rep(0.1 + 1e-6 * k, n)))
  b <- per(function(k) G(rep(0.1 + 1e-6 * k, n)))
  cat(sprintf("%s: %d nodes, value %.2f ms, gradient %.2f ms\n", way, n, 1e3 * a, 1e3 * b))
}
