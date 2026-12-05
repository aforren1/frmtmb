# The softmax families at large linear predictors. brms 2.24.0 factors
# the largest category out of its log_softmax() (#1951), which
# overflowed or underflowed; frmtmb's categorical, multinomial,
# dirichlet and dirichlet_multinomial densities, means and simulators
# must stay finite wherever the answer is a double. The referee is a
# 256-bit Rmpfr evaluation.

smt_cats <- c("a", "b", "c", "d")
# category 1 is the reference, at 0; a gap of 2m between the largest
# predictor and the smallest
smt_eta <- function(m) c(0, m, m + 0.5, -m)
smt_mp <- function(x) Rmpfr::mpfr(x, 256)
smt_lp <- function(e) {
  E <- smt_mp(e)
  mx <- max(e)
  E - mx - log(sum(exp(E - mx)))
}

test_that("the categorical density holds a gap of 2e6", {
  skip_if_not_installed("Rmpfr")
  fc <- frmtmb:::fam_categorical_impl(smt_cats)
  for (m in c(10, 800, 1e6)) {
    e <- smt_eta(m)
    ref <- Rmpfr::asNumeric(smt_lp(e))
    dp <- stats::setNames(as.list(e[-1]), fc$dpars)
    for (y in 1:4) {
      v <- fc$lpdf(y, dp, list())
      # the predictors are doubles of size m, so the log-sum carries an
      # ulp of m
      expect_lt(abs(v - ref[y]), 4 * m * .Machine$double.eps,
                label = paste(m, y))
    }
  }
})

test_that("the dirichlet densities hold a category whose softmax underflows", {
  skip_if_not_installed("Rmpfr")
  # with a predictor gap of 1600 a category's probability is exp(-1600),
  # which underflows: alpha = phi p was 0 and lgamma(0) made the density
  # -Inf where it is about -2398 (dev/ordinal-r87-softmax.R)
  phi <- 7
  fd <- frmtmb:::fam_dirichlet_impl(smt_cats, 1L)
  fm <- frmtmb:::fam_multinomial_impl(smt_cats, link_phi = "log")
  Yd <- matrix(c(0.1, 0.2, 0.3, 0.4), 1)
  Ym <- matrix(c(3, 1, 0, 2), 1)
  for (m in c(10, 800)) {
    e <- smt_eta(m)
    a <- phi * exp(smt_lp(e))
    ref_d <- lgamma(smt_mp(phi)) + sum((a - 1) * log(smt_mp(Yd)) - lgamma(a))
    T <- sum(Ym)
    ref_m <- lgamma(smt_mp(phi)) + lgamma(smt_mp(T + 1)) -
      lgamma(smt_mp(T + phi)) +
      sum(lgamma(Ym + a) - lgamma(a) - lgamma(smt_mp(Ym + 1)))
    dpd <- c(stats::setNames(as.list(e[-1]), setdiff(fd$dpars, "phi")),
             list(phi = phi))
    dpm <- c(stats::setNames(as.list(e[-1]), setdiff(fm$dpars, "phi")),
             list(phi = phi))
    for (k in list(list(fd, dpd, Yd, ref_d), list(fm, dpm, Ym, ref_m))) {
      lab <- paste(k[[1]]$family, m)
      ref <- Rmpfr::asNumeric(k[[4]])
      v <- k[[1]]$lpdf(k[[3]], k[[2]], list())
      expect_true(is.finite(v), label = lab)
      expect_lt(abs(v - ref) / abs(ref), 64 * .Machine$double.eps,
                label = lab)
      # and on the tape, with a finite gradient in the predictors
      nm <- setdiff(k[[1]]$dpars, "phi")
      tp <- RTMB::MakeTape(function(x) {
        k[[1]]$lpdf(k[[3]], c(stats::setNames(list(x[1], x[2], x[3]), nm),
                              list(phi = phi)), list())
      }, e[-1])
      expect_equal(as.numeric(tp(e[-1])), v, tolerance = 1e-12, label = lab)
      expect_true(all(is.finite(as.numeric(tp$jacobian(e[-1])))),
                  label = paste(lab, "gradient"))
    }
  }
})

test_that("the multinomial simulator draws at a predictor of 800", {
  # the plain sum of exp() overflowed at a predictor of 710, and every
  # draw stopped in rmultinom() on NaN probabilities
  fm <- frmtmb:::fam_multinomial_impl(smt_cats)
  e <- smt_eta(800)
  dp <- stats::setNames(as.list(e[-1]), fm$dpars)
  set.seed(1)
  s <- fm$sim(dp, list(trials = rep(6, 5)), 5L)
  expect_identical(dim(s), c(5L, 4L))
  # categories b and c carry the mass, in the ratio 1 : e^0.5
  expect_true(all(s[, c("a", "d")] == 0))
  expect_true(all(rowSums(s) == 6))
  P <- fm$post$mean_fn(dp, list(trials = 6))
  expect_equal(unname(P[1, ]), 6 * c(0, 1, exp(0.5), 0) / (1 + exp(0.5)),
               tolerance = 1e-14)
})
