# Fixtures drawn from the model, each a function of the ulp draw k: the
# covariate is scaled by 1 + 2e-15 k.
rordbeta <- function(m, phi, xi, kappa) {
  n <- length(m)
  p0 <- plogis(xi - m)
  p1 <- 1 - plogis(xi + kappa - m)
  u <- runif(n)
  mu <- plogis(m)
  y <- rbeta(n, mu * phi, (1 - mu) * phi)
  y[u < p0] <- 0
  y[u > 1 - p1] <- 1
  y
}
# cumulative probit, 3 categories taken, thres(4): Intercept[3] and [4]
# bound categories no row takes (the data of the release test)
fx_probit <- local({
  set.seed(3)
  x <- rnorm(200)
  y <- cut(x + rnorm(200), c(-Inf, -0.5, 0.5, Inf), labels = FALSE)
  function(k) {
    d <- data.frame(y = y, x = x * (1 + 2e-15 * k))
    frm(y | thres(4) ~ x, data = d, family = cumulative("probit"))
  }
})
# logistic latent (cumulative logit and acat), 3 categories taken
fx_thres <- local({
  set.seed(41)
  x <- rnorm(250)
  y <- cut(1.2 * x + rlogis(250), c(-Inf, -1, 1, Inf), labels = FALSE)
  function(k, family = cumulative(), nthres = 4, yy = y) {
    d <- data.frame(y = yy, x = x * (1 + 2e-15 * k))
    frm(stats::as.formula(paste0("y | thres(", nthres, ") ~ x")), data = d,
        family = family)
  }
})
# ordbeta with no exact 0: xi = -7 puts P(Y = 0) below 1e-3 on every row
ob_x <- local({
  set.seed(11)
  rnorm(300)
})
ob_y <- function(seed, xi, kappa) {
  set.seed(seed)
  rordbeta(0.3 + 0.5 * ob_x, 6, xi, kappa)
}
fx_ordbeta <- local({
  y <- ob_y(201, -7, 9)
  stopifnot(!any(y == 0), any(y == 1))
  g <- factor(rep(c("a", "b", "c"), length.out = 300))
  function(k, form = y ~ x) {
    d <- data.frame(y = y, x = ob_x * (1 + 2e-15 * k), g = g)
    frm(form, data = d, family = ordbeta())
  }
})
runoff_fixtures <- list(
  thres_probit = function(k) fx_probit(k),
  thres_acat = function(k) fx_thres(k, acat()),
  thres_sum_to_zero = function(k) {
    fx_thres(k, cumulative(threshold = "sum_to_zero"))
  },
  ordbeta_no0 = function(k) fx_ordbeta(k),
  ordbeta_no0_xig = function(k) fx_ordbeta(k, bf(y ~ x, xi ~ g)))
# the same models where every category, and both ends, have rows
control_fixtures <- list(
  thres_all = local({
    set.seed(41)
    x <- rnorm(250)
    y <- cut(1.2 * x + rlogis(250), c(-Inf, -1, 0, 1, Inf), labels = FALSE)
    function(k) {
      frm(y | thres(3) ~ x, family = cumulative(),
          data = data.frame(y = y, x = x * (1 + 2e-15 * k)))
    }
  }),
  ordbeta_both = local({
    y <- ob_y(301, -2, 4)
    stopifnot(any(y == 0), any(y == 1))
    function(k) {
      frm(y ~ x, family = ordbeta(),
          data = data.frame(y = y, x = ob_x * (1 + 2e-15 * k)))
    }
  }))
