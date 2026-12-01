# Lane parity3, item 7075: the data of case skew_se_ar_cond of
# dev/arspat-l1d.R, whose generator is copied here (ac_data(), base R only)
# so the exact-marginal scripts can source it without running that file.
# Default arguments are the case's: 12 groups of 6, seed 29.
ac_data <- function(ng = 12, nt = 6, seed = 29, tdf = NULL, re = 0) {
  set.seed(seed)
  d <- data.frame(g = factor(rep(seq_len(ng), each = nt)),
                  t = rep(seq_len(nt), ng))
  n <- nrow(d)
  d$x <- rnorm(n)
  d$x2 <- rnorm(n)
  d$h <- factor(rep(seq_len(max(1, ng %/% 2)), each = 2 * nt,
                    length.out = n))
  e <- unlist(lapply(seq_len(ng), function(i) {
    as.numeric(arima.sim(list(ar = 0.5), nt, sd = 0.7))
  }))
  if (!is.null(tdf)) e <- e * rep(sqrt(tdf / rchisq(ng, tdf)), each = nt)
  d$s <- runif(n, 0.2, 0.6)
  d$y <- 1 + 0.7 * d$x + e + rnorm(n, 0, d$s) +
    rnorm(nlevels(d$h))[d$h] * re
  d
}
