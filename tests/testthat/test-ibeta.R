# The atomics of the log incomplete beta (R/ibeta.R) against closed forms.

# value and derivatives to fourth order of `f` at `p`, one tape each
derivs <- function(f, p) {
  T0 <- RTMB::MakeTape(f, p)
  T1 <- T0$jacfun()
  T2 <- T1$jacfun()
  T3 <- T2$jacfun()
  T4 <- T3$jacfun()
  lapply(list(T0, T1, T2, T3, T4), function(g) as.numeric(g(p)))
}

test_that("every derivative to the fourth order is the closed form's", {
  # I_x(a, 1) = x^a and I_x(1, b) = 1 - (1 - x)^b, in the logit of x and
  # the log of the shape. The shape held at 1 is data, x and the other
  # are on the tape. A tail with shape s falls by e^s per unit of the
  # logit, so its derivatives of order k have the scale s^k
  for (u in c(-9, -0.7, 0, 1.3, 6)) for (sh in c(0.02, 0.8, 5, 400)) {
    p <- c(u, log(sh))
    x <- function(p) 1 / (1 + exp(-p[1]))
    y <- function(p) 1 / (1 + exp(p[1]))
    lx <- function(p) -log1p(exp(-p[1]))
    ly <- function(p) -log1p(exp(p[1]))
    two <- frmtmb:::log_ibeta_two
    pairs <- list(
      list(function(p) two(x(p), y(p), exp(p[2]), 1)$lF,
           function(p) exp(p[2]) * lx(p)),
      list(function(p) two(x(p), y(p), exp(p[2]), 1)$lS,
           function(p) log(-expm1(exp(p[2]) * lx(p)))),
      list(function(p) two(x(p), y(p), 1, exp(p[2]))$lS,
           function(p) exp(p[2]) * ly(p)),
      list(function(p) two(x(p), y(p), 1, exp(p[2]))$lF,
           function(p) log(-expm1(exp(p[2]) * ly(p)))))
    for (i in seq_along(pairs)) {
      got <- derivs(pairs[[i]][[1]], p)
      ref <- derivs(pairs[[i]][[2]], p)
      for (k in 1:5) {
        ok <- is.finite(ref[[k]])
        expect_lt(max(abs(got[[k]] - ref[[k]])[ok] /
                        pmax(1, sh^(k - 1), abs(ref[[k]][ok]))),
                  1e-11, label = sprintf("pair %d order %d u %g shape %g",
                                        i, k - 1L, u, sh))
      }
    }
  }
})

test_that("a shape's derivatives do not depend on x being on the tape", {
  x <- c(1e-12, 0.02, 0.3, 0.5, 0.9, 1 - 1e-9)
  f <- function(tape_x) function(p) {
    X <- if (tape_x) x + 0 * p[1] else x
    r <- frmtmb:::log_ibeta_two(X, 1 - X, 2.3 * exp(p[1]), 0.4 * exp(p[2]))
    sum(r$lF) + 2 * sum(r$lS)
  }
  a <- derivs(f(TRUE), c(0.1, -0.2))
  b <- derivs(f(FALSE), c(0.1, -0.2))
  for (k in 1:5) expect_equal(a[[k]], b[[k]], tolerance = 1e-9)
})

test_that("the pair is symmetric and finite over the shapes", {
  s <- c(1e-6, 1e-2, 1, 12, 1e3, 1e7)
  for (a in s) for (b in s) {
    m <- a / (a + b)
    # the mean itself, where RTMB::pbeta()'s derivatives are NaN
    for (x in c(m, m / 2, 1e-300, 0.5)) {
      r <- frmtmb:::ibeta_row(x, 1 - x, a, b, 4L, TRUE)
      expect_true(all(is.finite(unlist(r))),
                  label = sprintf("a %g b %g x %g", a, b, x))
    }
    r <- frmtmb:::ibeta_row(0.3, 0.7, a, b, 2L, FALSE)
    q <- frmtmb:::ibeta_row(0.7, 0.3, b, a, 2L, FALSE)
    expect_equal(r[[1]], q[[2]][c(1, 3, 2, 6, 5, 4)], tolerance = 1e-12)
  }
})

test_that("the value holds where stats::pbeta() underflows", {
  # Rmpfr::pbetaI() at 300 bits; stats::pbeta(log.p = TRUE) is 7.9e-4 off
  v <- frmtmb:::log_ibeta_two(0.99, 0.01, 1e5, 7)$lF
  expect_equal(v, -970.16014318, tolerance = 1e-11)
  F <- RTMB::MakeTape(function(p) {
    frmtmb:::log_ibeta_two(0.99, 0.01, exp(p), 7)$lF
  }, 0)
  expect_equal(F(log(1e5)), v, tolerance = 1e-12)
})

test_that("an end of the support and a shape off it give their limits", {
  r <- frmtmb:::ibeta_row(0, 1, 2, 3, 2L, FALSE)
  expect_equal(r[[1]], c(-Inf, 0, 0, 0, 0, 0))
  expect_equal(r[[2]], numeric(6))
  expect_true(all(is.nan(unlist(frmtmb:::ibeta_row(0.3, 0.7, -1, 3, 1L,
                                                   TRUE)))))
})

test_that("a row depends on its own parameters alone", {
  # one node over all rows, or a term shared by them, would couple every
  # random effect with every other in the Hessian
  F <- RTMB::MakeTape(function(p) {
    r <- frmtmb:::log_ibeta_two(rep(0.3, 6), rep(0.7, 6), exp(p), 2 + 0 * p)
    sum(r$lF) + sum(r$lS)
  }, numeric(6))
  H <- F$jacfun()$jacfun(sparse = TRUE)(numeric(6))
  expect_equal(Matrix::nnzero(H), 6)
  expect_true(all(Matrix::diag(H) != 0))
})

test_that("the derivatives keep their precision at a shape that ran off", {
  # a negative binomial at its poisson limit. References at 80 digits; the
  # slopes in the log shape fall as 1 / shape, so a cancellation of terms
  # near 1 / shape would show as a slope of any size
  ref <- rbind(
    c(8, 0.0001013915756434709, -0.0001012506736931403),
    c(16, 3.406038050294818e-8, -3.406036461657111e-8),
    c(30, 2.832219778176861e-14, -2.832219778175763e-14)
  )
  F <- RTMB::MakeTape(function(l) {
    frmtmb:::nbinom_cdf_log(4, log(2.7), l)[["lF"]]
  }, 1)
  J <- F$jacfun()
  H <- J$jacfun()
  for (i in seq_len(nrow(ref))) {
    expect_lt(abs(J(ref[i, 1]) - ref[i, 2]), 1e-12)
    expect_lt(abs(H(ref[i, 1]) - ref[i, 3]), 1e-10)
  }
  expect_equal(frmtmb:::ibeta_psi_diff(1e10, 6, 4L) /
                 c(-5.9999999985e-10, 5.999999997e-20, -1.1999999991e-29,
                   3.5999999964e-39), rep(1, 4), tolerance = 1e-12)
  # the series and the difference meet at 30
  expect_equal(frmtmb:::ibeta_psi_diff(31.5, 0.5, 4L) /
                 c(-0.01599897632742452, 0.0005119017483715958,
                   -3.275542713969214e-5, 3.143716984724419e-6),
               rep(1, 4), tolerance = 1e-12)
})
