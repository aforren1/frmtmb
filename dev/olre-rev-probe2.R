# Reviewer: the exact marginal of y | weights(w) ~ x + (1 | obs),
# sigma ~ 1 + offset(o), with o = log(w) / 2, profiled over tau. Flat only
# where the weights in each cell sum to the cell's row count.
set.seed(1)
n <- 400
x <- rnorm(n)
y <- 1 + x + rnorm(n, 0, 0.5) + rnorm(n, 0, 0.5)
ll_exact <- function(p, tau, w, o) {
  s <- exp(p[3] + o)
  r <- y - p[1] - p[2] * x
  sum(-w * log(s) - w / 2 * log(2 * pi) + 0.5 * log(2 * pi * s^2 / w) +
        stats::dnorm(r, 0, sqrt(tau^2 + s^2 / w), log = TRUE))
}
for (wv in list(c(1, 1), c(0.5, 1.5), c(0.5, 1.2), c(0.8, 0.8))) {
  w <- rep(wv, length.out = n)
  o <- 0.5 * log(w)
  taus <- c(0.05, 0.2, 0.35, 0.5, 0.6)
  pl <- vapply(taus, function(t) {
    fn <- function(p) { v <- -ll_exact(p, t, w, o); if (is.finite(v)) v else 1e10 }
    o1 <- stats::optim(c(1, 1, log(0.6)), fn, control = list(reltol = 1e-12, maxit = 5000))
    -stats::optim(o1$par, fn, method = "BFGS", control = list(reltol = 1e-14))$value
  }, 0)
  cat(sprintf("w %s (sum(1 - w) = %.1f): ", paste(wv, collapse = "/"), sum(1 - w)),
      paste(sprintf("%.2f:%.3f", taus, pl), collapse = " "), "\n")
}
