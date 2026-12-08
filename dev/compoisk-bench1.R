# Lane compoisk, fix round: the per-call overhead that one atomic node
# per row would pay. cmp_sums() on one row at orders 0, 1 and 4 (mean 20
# and 3000, nu 0.5), against the same work for 400 rows in one call; and
# an RTMB::ADjoint() node per element (a trivial f) on a tape of 400.
source("C:/Users/adf44/source/r/frmtmb-wt-compoisk/dev/compoisk-libs.R")
compoisk_header()
library(RTMB)
ns <- asNamespace("frmtmb")
tm <- function(f, k = 200) {
  t0 <- proc.time()[["elapsed"]]
  for (i in seq_len(k)) f()
  (proc.time()[["elapsed"]] - t0) / k
}
for (m in c(20, 3000)) {
  nu <- 0.5
  ll <- nu * log(m)
  for (o in c(0L, 1L, 4L)) {
    a <- tm(function() ns$cmp_sums(ll, nu, 7, 7, 0, o))
    b <- tm(function() ns$cmp_sums(rep(ll, 400), rep(nu, 400), rep(7, 400),
                                    rep(7, 400), rep(0, 400), o), k = 5)
    cat(sprintf("mean %g order %d: one row %.1f us; 400 rows %.1f ms (%.1f us a row)\n",
                m, o, 1e6 * a, 1e3 * b, 1e6 * b / 400))
  }
}
id <- ADjoint(function(x) x, function(x, y, dy) dy, name = "id")
F <- MakeTape(function(u) {
  s <- 0
  for (i in seq_along(u)) s <- s + id(u[i])
  s
}, rep(0.1, 400))
a <- tm(function() F(rep(0.2, 400)), k = 50)
G <- F$jacfun()
b <- tm(function() G(rep(0.2, 400)), k = 50)
cat(sprintf("400 ADjoint identity nodes: forward %.2f ms, gradient %.2f ms\n",
            1e3 * a, 1e3 * b))
