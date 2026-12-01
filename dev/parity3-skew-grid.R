# Lane parity3, item 7075: the exact marginal log-likelihood of the
# skew_normal() + se(s, sigma = TRUE) + ar(t, g) model by deterministic
# quadrature, as a check of the importance sampler in
# dev/parity3-skew-exact.R (sourced for the model and the data).
#
# In frmtmb's coordinates the latents of one group form a Markov chain:
# row t reads only e_t = z_t + ar z_{t-1}. So the 6-dimensional integral
# is a forward recursion on a grid of one z,
#   a_1(z) = phi(z) f(y_1 | e = z),
#   a_t(z) = phi(z) sum_j w_j a_{t-1}(z_j) f(y_t | e = z + ar z_j),
#   p(y_g) = sum_j w_j a_6(z_j),
# with the trapezoid rule on [-L, L] at step h. The error is read by
# halving h. Sourced by dev/parity3-skew-check.R.
# the log density alone, lighter than sn_parts() on an n x n grid
sn_lp <- function(y, mu, sigma, alpha) {
  delta <- alpha / sqrt(1 + alpha^2)
  omega <- sigma / sqrt(1 - 2 / pi * delta^2)
  z <- (y - mu + omega * delta * sqrt(2 / pi)) / omega
  log(2) - log(omega) + dnorm(z, log = TRUE) + pnorm(alpha * z, log.p = TRUE)
}

grid_ll <- function(th, h = 0.01, L = 8) {
  p <- unpack(th)
  zg <- seq(-L, L, by = h)
  n <- length(zg)
  w <- rep(h, n)
  w[c(1, n)] <- h / 2
  lphi <- dnorm(zg, log = TRUE)
  sum(vapply(G, function(r) {
    eta0 <- as.vector(X[r, ] %*% p$beta)
    sig <- sqrt(p$sigma^2 + d$s[r]^2)
    lf <- function(t, e) {
      sn_lp(d$y[r[t]], eta0[t] + p$sderr * e, sig[t], p$alpha)
    }
    la <- lphi + lf(1, zg)
    for (t in 2:k) {
      # K[i, j] = f(y_t | z_i + ar z_j), on the log scale, scaled by the
      # largest entry of a_{t-1} so that nothing underflows
      lK <- matrix(lf(t, outer(zg, p$ar * zg, "+")), n, n)
      m <- max(la)
      v <- exp(la - m) * w
      mk <- max(lK)
      s <- as.vector(exp(lK - mk) %*% v)
      la <- lphi + log(s) + m + mk
    }
    m <- max(la)
    m + log(sum(w * exp(la - m)))
  }, 0))
}
