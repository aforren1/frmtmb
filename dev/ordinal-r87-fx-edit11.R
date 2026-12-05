# Lane ordinal, fix round 1 (review findings 1 and 8): test-ordinal-tails.R
# on a thinner grid with one tape per family and link, and the crossed
# cs() rows of the one-step density.
f <- "C:/Users/adf44/source/r/frmtmb-wt-ordinal/tests/testthat/test-ordinal-tails.R"
s <- paste(readLines(f), collapse = "\n")
r <- function(s, a, b) {
  stopifnot(length(gregexpr(a, s, fixed = TRUE)[[1]]) == 1,
            gregexpr(a, s, fixed = TRUE)[[1]][1] > 0)
  sub(a, b, s, fixed = TRUE)
}
s <- r(s, "ordt_eta <- c(-1e8, -1e4, -1000, -60, -40, 0, 40, 60, 1000, 1e4, 1e8)",
"# 1e8: cauchit's categories; 1e4 and 1000: past probit's switch to its
# tail series and cloglog's clamp; 40: where the logit saturates
ordt_eta <- c(-1e8, -1e4, -1000, -40, 0, 40, 1000, 1e4, 1e8)")
s <- r(s, "      # one tape over every point, with a common shift of eta: a term
      # one row does not read must not reach the gradient of the sum
      tp <- RTMB::MakeTape(function(s) {
        sum(ff$lpdf(pts$y, dp(pts$eta + s), list(), ex))
      }, 0)
      g <- as.numeric(tp$jacobian(0))
      expect_true(is.finite(g), label = paste(lab, \"gradient\"))
      expect_lt(abs(g - sum(pts$dref)) / max(1, abs(sum(pts$dref))), 1e-7,
                label = paste(lab, \"gradient value\"))
      # each point's own derivative
      gi <- vapply(seq_len(nrow(pts)), function(i) {
        tpi <- RTMB::MakeTape(function(e) {
          ff$lpdf(pts$y[i], dp(e), list(), ex)
        }, pts$eta[i])
        as.numeric(tpi$jacobian(pts$eta[i]))
      }, 0)
      expect_lt(max(abs(gi - pts$dref) / pmax(1, abs(pts$dref))), 1e-7,
                label = paste(lab, \"derivative\"))", "      # one tape over every point: each row's derivative in its own eta,
      # and a term one row does not read must not reach another row's
      tp <- RTMB::MakeTape(function(e) {
        ff$lpdf(pts$y, dp(e), list(), ex)
      }, pts$eta)
      J <- as.matrix(tp$jacobian(pts$eta))
      expect_true(all(is.finite(J)), label = paste(lab, \"gradient\"))
      expect_identical(J[row(J) != col(J)], numeric(nrow(pts)^2 - nrow(pts)),
                       label = paste(lab, \"no row reads another\"))
      expect_lt(max(abs(diag(J) - pts$dref) / pmax(1, abs(pts$dref))), 1e-7,
                label = paste(lab, \"derivative\"))")
s <- r(s, "test_that(\"the grouped-threshold densities are finite in the same tails\", {",
"test_that(\"a crossed cs() category leaves the other rows' one-step density\", {
  # The one-step density cannot index the category, its response being
  # on the tape, so every category's term is multiplied by an indicator;
  # a crossed pair's log is NaN, and 0 * NaN made every row NaN. Rows 2
  # and 3 have category 3 crossed and take categories 1 and 4
  osa <- methods::getClass(\"osa\", where = asNamespace(\"RTMB\"))
  cs <- matrix(c(0, 0, 0, 0, -2, 0, 0, -2, 0), 3, 3, byrow = TRUE)
  raw <- c(-1, log(0.5), log(1))
  y <- c(2, 1, 4)
  dp <- list(mu = c(0, 0, 0), disc = c(1, 1, 1), .cs = cs)
  for (lk in c(\"logit\", \"probit\", \"cauchit\")) {
    fam <- cumulative(lk)
    a <- fam$lpdf(y, dp, list(), list(tau_raw = raw))
    b <- fam$lpdf(methods::new(osa, x = y, keep = matrix(1, 3, 1)), dp,
                  list(), list(tau_raw = raw))
    expect_true(all(is.finite(a)), label = lk)
    expect_lt(max(abs(as.numeric(b) - a) / abs(a)), 1e-12, label = lk)
    # a row that takes the crossed category is undefined on both paths
    a3 <- fam$lpdf(c(2, 3, 4), dp, list(), list(tau_raw = raw))
    b3 <- fam$lpdf(methods::new(osa, x = c(2, 3, 4), keep = matrix(1, 3, 1)),
                   dp, list(), list(tau_raw = raw))
    expect_true(is.nan(a3[2]) && is.nan(as.numeric(b3)[2]), label = lk)
    expect_equal(as.numeric(b3)[-2], a3[-2], tolerance = 1e-12, label = lk)
  }
})

test_that(\"a cs() fit with two crossed rows keeps its other residuals\", {
  skip_on_cran()
  # 300 rows, the last six at extreme x, where two rows' other
  # thresholds cross at the fit: the one-step residuals of the other
  # rows stay finite (all 300 were lost when a crossed category reached
  # every row)
  set.seed(20261203)
  n <- 300
  d <- data.frame(x = c(rnorm(n - 6), c(-6, -5, -4, 4, 5, 6)))
  u <- rlogis(n) + 0.5 * d$x
  d$y <- 1L + (u > -1 + 0.4 * d$x) + (u > 0.3) + (u > 1.5 - 0.4 * d$x)
  fit <- allow_warnings(frm(y ~ cs(x), family = cumulative(), data = d),
                        \"Category specific effects\")
  est <- fit$estimates
  lp <- Filter(function(l) identical(l$dpar, \"mu\"), fit$frame$linpreds)[[1L]]
  b <- est[[lp$cs[[1L]]$par]]
  tau <- frmtmb:::ord_threshold_values(family(fit), est$tau_raw)
  thr <- matrix(tau, n, 3, byrow = TRUE) - outer(d$x, b)
  crossed <- which(apply(thr, 1, function(t) any(diff(t) <= 0)))
  expect_gt(length(crossed), 0)
  r <- allow_warnings(residuals(fit, type = \"osa\")[, \"Estimate\"],
                      \"one-step-ahead residuals are not finite\")
  expect_true(all(is.finite(r[-crossed])))
})

test_that(\"the grouped-threshold densities are finite in the same tails\", {")
writeLines(strsplit(s, "\n")[[1]], f)
cat("EDIT11 DONE\n")
