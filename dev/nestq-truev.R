# Lane nestq: the independent integral of dev/nestq-dstarts-nest.R's
# true_nll() (stats::integrate over each ga effect and, inside it, each
# ga:gb effect, rel.tol 1e-9, brms's skew-normal density dsn()), with the
# inner integrand vectorized over the nodes instead of a vapply() per
# node. Same integrals, same tolerances; dev/nestq-reftime.R compares the
# two. Needs dsn() from the dstarts script.
true_v <- function(p, d, tol = 1e-9) {
  eta <- p[[1]] + p[[2]] * d$x
  sg <- exp(p[[3]]); al <- p[[4]]; s1 <- exp(p[[5]]); s2 <- exp(p[[6]])
  tot <- 0
  for (g in levels(d$ga)) {
    rows <- which(d$ga == g)
    cells <- split(rows, droplevels(d$gb[rows]))
    inner <- function(u, r) {
      yr <- d$y[r]; er <- eta[r]
      vapply(u, function(uu) stats::integrate(function(t) {
        m <- outer(er + s1 * uu, s2 * t, `+`)
        lp <- log(dsn(matrix(yr, length(r), length(t)), m, sg, al))
        exp(colSums(lp)) * dnorm(t)
      }, -9, 9, subdivisions = 500L, rel.tol = tol)$value, 0)
    }
    outer_v <- stats::integrate(function(u) {
      v <- dnorm(u)
      for (r in cells) v <- v * inner(u, r)
      v
    }, -9, 9, subdivisions = 500L, rel.tol = tol)$value
    tot <- tot - log(outer_v)
  }
  tot
}
