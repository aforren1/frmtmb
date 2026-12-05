# Lane ordinal, fix round 1: test-numerical-robustness.R follows the
# links (the probit tail without its series remainder; cauchit's and
# cloglog's ordinal fields).
f <- "C:/Users/adf44/source/r/frmtmb-wt-ordinal/tests/testthat/test-numerical-robustness.R"
s <- paste(readLines(f), collapse = "\n")
r <- function(s, a, b) {
  stopifnot(length(gregexpr(a, s, fixed = TRUE)[[1]]) == 1,
            gregexpr(a, s, fixed = TRUE)[[1]][1] > 0)
  sub(a, b, s, fixed = TRUE)
}
s <- r(s, 'for (f in c("linkfun", "linkinv", "mu_eta", "logit_eta", "log_eta")) {',
          'for (f in c("linkfun", "linkinv", "mu_eta", "logit_eta",
                "ord_logit_eta", "log_eta")) {')
s <- r(s, "  # past |eta| = 1000 it continues as the tail's asymptotic series,
  # which keeps it increasing and odd, and is R's own pnorm() tail: the
  # leading term alone, through 0.86.0, was 2.3 off at eta = 1e4
  # (4.6e-8 relative), where brms 2.24.0's log_Phi() is exact
  far <- c(1001, 2000, 1e4, 1e6, 1e8)
  q <- probit$logit_eta(far)
  expect_true(all(diff(c(probit$logit_eta(1000), q)) > 0))
  expect_identical(probit$logit_eta(-far), -q)
  ref <- stats::pnorm(-far, log.p = TRUE)
  expect_lt(max(abs(probit$logit_eta(-far) - ref) / abs(ref)),
            4 * .Machine$double.eps)
  # and so is its derivative, -dlog(pnorm(-x)) / dx = dnorm(x) /
  # pnorm(-x), whose own series is x + 1 / x - 2 / x^3 to double
  # precision here; the leading term's was x, 1e-6 off at 1000
  tp <- RTMB::MakeTape(function(p) probit$logit_eta(p), far[1])
  g <- vapply(far, function(x) as.numeric(tp$jacobian(x)), 0)
  want <- far + 1 / far - 2 / far^3
  expect_lt(max(abs(g - want) / want), 16 * .Machine$double.eps)
})", "  # past |eta| = 1000 it continues as the tail's asymptotic series to
  # its log term, which keeps it increasing and odd, and is R's own
  # pnorm() tail to the first term it leaves out, 1 / eta^2 at 1000:
  # the quadratic alone was 2.3 off at eta = 1e4 (4.6e-8 relative),
  # where brms 2.24.0's log_Phi() is exact
  far <- c(1001, 2000, 1e4, 1e6, 1e8)
  q <- probit$logit_eta(far)
  expect_true(all(diff(c(probit$logit_eta(1000), q)) > 0))
  expect_identical(probit$logit_eta(-far), -q)
  ref <- stats::pnorm(-far, log.p = TRUE)
  left_out <- 1 / 1000^2
  expect_lt(max(abs(probit$logit_eta(-far) - ref)), 2 * left_out)
  # and so is its derivative, -dlog(pnorm(-x)) / dx = dnorm(x) /
  # pnorm(-x), x + 1 / x - 2 / x^3 to double precision here; the
  # quadratic's was x, 1e-6 off at 1000, and the term left out is
  # 2 / x^3
  tp <- RTMB::MakeTape(function(p) probit$logit_eta(p), far[1])
  g <- vapply(far, function(x) as.numeric(tp$jacobian(x)), 0)
  want <- far + 1 / far - 2 / far^3
  expect_lt(max(abs(g - want) / want - 2 / far^4), 16 * .Machine$double.eps)
})")
s <- r(s, 'test_that("cauchit\'s log-odds reads each tail directly", {
  cc <- frmtmb:::frmtmb_links$cauchit
  expect_null(cc$log_eta)', 'test_that("cauchit\'s ordinal log-odds reads each tail directly", {
  cc <- frmtmb:::frmtmb_links$cauchit
  expect_null(cc$log_eta)
  # the binomial-type densities keep the plain round trip, which holds
  # 8 digits of one probability to 3.2e9
  expect_null(cc$logit_eta)
  q <- cc$ord_logit_eta')
s <- r(s, "  expect_lt(max(abs(cc$logit_eta(e) - want) / pmax(1, abs(want))),
            8 * .Machine$double.eps)
  expect_identical(cc$logit_eta(-e), -cc$logit_eta(e))", "  expect_lt(max(abs(q(e) - want) / pmax(1, abs(want))),
            8 * .Machine$double.eps)
  expect_identical(q(-e), -q(e))")
s <- r(s, "  rob <- RTMB::logspace_sub(-cc$logit_eta(b), -cc$logit_eta(a)) +
    frmtmb:::log_inv_logit(cc$logit_eta(a)) +
    frmtmb:::log_inv_logit(cc$logit_eta(b))", "  rob <- RTMB::logspace_sub(-q(b), -q(a)) +
    frmtmb:::log_inv_logit(q(a)) + frmtmb:::log_inv_logit(q(b))")
s <- r(s, "  qa <- cc$logit_eta(a)
  tol <- 16 * .Machine$double.eps * qa / (qa - cc$logit_eta(b))", "  qa <- q(a)
  tol <- 16 * .Machine$double.eps * qa / (qa - q(b))")
s <- r(s, 'test_that("cloglog\'s log-odds stays finite, with its derivative, past 709.78", {
  # exp(eta) overflows at 709.78: the log-odds was Inf beyond, and the
  # derivative of log F, 0 there, came out 0 * Inf = NaN
  # (dev/ordinal-r87-probe.R)
  cl <- frmtmb:::frmtmb_links$cloglog
  # exact up to there: log(1 - F) = -exp(eta)
  for (e0 in c(40, 700, 709.5)) {
    expect_equal(-frmtmb:::log1m_inv_logit(cl$logit_eta(e0)), exp(e0),
                 tolerance = 4 * .Machine$double.eps)
  }
  for (e0 in c(709.79, 1000, 1e16, 1e300)) {
    q <- cl$logit_eta(e0)
    expect_true(is.finite(q), label = paste("q at", e0))
    expect_identical(frmtmb:::log_inv_logit(q), 0)
    tp <- RTMB::MakeTape(function(p) frmtmb:::log_inv_logit(cl$logit_eta(p)),
                         e0)
    expect_identical(as.numeric(tp$jacobian(e0)), 0, label = paste(e0))
  }
})', 'test_that("cloglog\'s ordinal log-odds stays finite, with its derivative", {
  # exp(eta) overflows at 709.78: the log-odds was Inf beyond, and the
  # derivative of log F, 0 there, came out 0 * Inf = NaN
  # (dev/ordinal-r87-probe.R)
  cl <- frmtmb:::frmtmb_links$cloglog
  q <- cl$ord_logit_eta
  # the same number as logit_eta up to the clamp at 500, where
  # log(1 - F) = -exp(eta) is exact
  for (e0 in c(-50, -3, 0, 1, 40, 499.5)) {
    expect_identical(q(e0), cl$logit_eta(e0))
  }
  expect_equal(-frmtmb:::log1m_inv_logit(q(499.5)), exp(499.5),
               tolerance = 4 * .Machine$double.eps)
  # past it a finite stand-in, with the derivative of a certain category
  # 0, also at an eta whose ulp is 256 or 1024, where the clamp lands on
  # the multiple of that ulp nearest 500
  for (e0 in c(500.5, 709.5, 709.79, 1000, 1e16, 2^60 + 2^9,
               2^62 + 2^11, 1e300)) {
    expect_true(is.finite(q(e0)), label = paste("q at", e0))
    expect_identical(frmtmb:::log_inv_logit(q(e0)), 0)
    tp <- RTMB::MakeTape(function(p) frmtmb:::log_inv_logit(q(p)), e0)
    expect_identical(as.numeric(tp$jacobian(e0)), 0, label = paste(e0))
    tp <- RTMB::MakeTape(function(p) frmtmb:::log1m_inv_logit(q(p)), e0)
    expect_true(is.finite(as.numeric(tp$jacobian(e0))), label = paste(e0))
  }
})')
writeLines(strsplit(s, "\n")[[1]], f)
cat("EDIT10 DONE\n")
