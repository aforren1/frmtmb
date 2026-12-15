# frechet y ~ x whose shape runs to the edge nu = 1, where the mean is
# infinite: the design case of frechet_ridge_gain() (the edge verdict).
case <- list(
  id = "d-po-frechet-edge",
  kind = "DEFECT",
  source = paste(
    "path frechet_ridge_gain (round R2, lane r2cases part 2): its design",
    "case, tests/testthat/test-family-fitend.R fe_frechet_data(9031) (n 300,",
    "nu0 1.1); on 0.82.0 the fit ran to nu = 1 + 4.9e-9 with the mean",
    "intercept at 17.38 and gave only the SE warning"),
  mechanism = "shape at its limit",
  family_group = "extreme",
  extension = "core",
  re = "none",
  method = "ML",
  packages = character(0),
  seed = 9031L,
  data = function(seed) {
    set.seed(seed)
    n <- 300
    nu0 <- 1.1
    d <- data.frame(x = stats::rnorm(n))
    d$y <- exp(0.5 + 0.3 * d$x) / gamma(1 - 1 / nu0) *
      stats::rexp(n)^(-1 / nu0)
    d
  },
  fit = function(d, ...) frm(y ~ x, family = frechet(), data = d, ...),
  ref = list(
    # No maximum: the likelihood rises toward nu = 1 with the scale held
    # (mu runs to infinity). The supremum is the nu = 1 Frechet likelihood
    # in the scale s = exp(c0 + c1 x): log f = log s - 2 log y - s / y,
    # concave in (c0, c1), maximized by Newton's method below on draw 0's
    # data. A ulp draw moves it by far less than any gap scored.
    no_max = TRUE,
    sup = local({
      set.seed(9031)
      n <- 300
      x <- stats::rnorm(n)
      y <- exp(0.5 + 0.3 * x) / gamma(1 - 1 / 1.1) * stats::rexp(n)^(-1 / 1.1)
      X <- cbind(1, x)
      cf <- c(log(n / sum(1 / y)), 0)
      for (i in 1:100) {
        s <- drop(exp(X %*% cf))
        g <- colSums(X * (1 - s / y))
        H <- -crossprod(X * sqrt(s / y))
        step <- solve(H, g)
        cf <- cf - step
        if (max(abs(step)) < 1e-14) break
      }
      s <- drop(exp(X %*% cf))
      -sum(log(s) - 2 * log(y) - s / y)
    })
  )
)
