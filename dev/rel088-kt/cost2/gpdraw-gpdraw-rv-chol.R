# Review of lane gpdraw: the per-draw dense work of gp_field_newton() at
# m positions without a fit (a fit at 2000 positions passes the 4 GB cap:
# 904 MB peak at 500). One gaussian draw does: K (m x m exp), K[p, p],
# chol, t(), C = sd^2 K, M = C + diag, chol(M), two triangular solves with
# C %*%, and the Matheron draw (L %*% z, two solves, C %*%). Timed best of 3.
# Args: m
m <- as.integer(commandArgs(TRUE)[1])
cat("R", R.version.string, "BLAS", extSoftVersion()[["BLAS"]], "\n")
set.seed(1)
x <- sort(stats::runif(m, 0, 10))
d2 <- outer(x, x, "-")^2
p <- sample.int(m)
one <- function() {
  K <- exp(-d2 / (2 * 1.2^2)) + diag(1e-12, m)
  L <- t(chol(K[p, p]))
  C <- 0.8^2 * K
  M <- C
  diag(M) <- diag(M) + 0.09
  R <- chol(M)
  f <- as.vector(C %*% backsolve(R, backsolve(R, stats::rnorm(m),
                                              transpose = TRUE)))
  f0 <- numeric(m)
  f0[p] <- 0.8 * as.vector(L %*% stats::rnorm(m))
  f <- f + f0 - as.vector(C %*% backsolve(R, backsolve(R, f0,
                                                        transpose = TRUE)))
  forwardsolve(L, f[p])
}
tt <- Inf
for (r in 1:3) {
  t0 <- proc.time()[[3]]
  invisible(one())
  tt <- min(tt, proc.time()[[3]] - t0)
}
cat(sprintf("CHOL m %d | one draw's dense work %.3fs | 1000 draws %.0fs\n",
            m, tt, 1000 * tt))
