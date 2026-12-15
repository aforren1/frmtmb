# The fixtures of dev/olre-accept.R (copied verbatim), for dev/olre-brms.R.
fx_mo <- function() {
  set.seed(1)
  n <- 400
  d <- data.frame(x = rnorm(n), z = sample(1:4, n, TRUE), obs = factor(seq_len(n)))
  d$y <- 1 + d$x + rnorm(n, 0, 0.5) + rnorm(n, 0, c(0.3, 0.5, 0.6, 1.0)[d$z])
  d
}
fx_mo_x <- function() {
  set.seed(2)
  n <- 400
  d <- data.frame(x = rnorm(n), z = sample(1:4, n, TRUE), obs = factor(seq_len(n)))
  lsig <- log(c(0.3, 0.5, 0.6, 1.0))[d$z] + 0.6 * d$x
  d$y <- 1 + d$x + rnorm(n, 0, 0.5) + rnorm(n, 0, exp(lsig))
  d
}
fx_resig <- function() {
  set.seed(301)
  n <- 300
  d <- data.frame(x = rnorm(n), h = factor(sample(seq_len(30), n, TRUE)),
                  obs = factor(seq_len(n)))
  u <- rnorm(30, 0, 0.4)
  d$y <- 1 + d$x + rnorm(n, 0, 0.5) + rnorm(n, 0, 0.6 * exp(u[d$h]))
  d
}
fx_nl <- function() {
  set.seed(4)
  n <- 200
  d <- data.frame(x = rnorm(n), g1 = factor("a"))
  d$y <- 1.7 + rnorm(n, 0, 0.6)
  d$y_slope <- 1 + 0.7 * d$x + rnorm(n, 0, 0.6)
  d
}
