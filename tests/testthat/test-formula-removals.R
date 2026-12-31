# A `-` in a formula beside special and group-level terms: brms reads the
# labels of terms(), and the parser takes the specials out of the sum first.

frm_fe <- function(rhs) {
  lp <- frmtmb:::parse_linpred(stats::as.formula(paste("~", rhs)),
                               globalenv())
  tt <- stats::terms(lp$fixed)
  list(int = attr(tt, "intercept"), labels = attr(tt, "term.labels"))
}

removal_specials <- c("s(x)", "t2(x, w)", "gp(x)", "(1 | h)", "(z || h)",
                      "diag(z | h)", "mo(k)", "me(x, w)", "mi(x)",
                      "ar(t, h)", "(1 | h/f)", "(mo(k) | h)")

test_that("removing the intercept works beside every special term", {
  for (s in removal_specials) {
    for (rhs in c("%s - 1", "z + %s - 1", "%s - 1 + z", "z + (%s - 1)",
                  "z + %s + w - 1", "0 + %s + z - w")) {
      f <- gsub("%s", s, rhs, fixed = TRUE)
      expect_identical(frm_fe(f)$int, 0L, label = f)
    }
    f <- paste("z +", s, "- 1 + 1")
    expect_identical(frm_fe(f), list(int = 1L, labels = "z"), label = f)
  }
})

test_that("a removed term goes and the others keep their place", {
  expect_identical(frm_fe("z * w + s(x) - w - 1"),
                   list(int = 0L, labels = c("z", "z:w")))
  # a special can be removed too
  lp <- frmtmb:::parse_linpred(~ s(x) + z + (1 | h) - s(x) - (1 | h),
                               globalenv())
  expect_length(lp$smooth, 0L)
  expect_length(lp$re, 0L)
  # a `-` inside a term is no removal
  k <- 8
  lp <- frmtmb:::parse_linpred(~ z + s(x, k = k - 1) + (1 | h),
                               environment())
  expect_identical(lp$smooth[[1L]]$bs.dim, 7)
  expect_identical(attr(stats::terms(lp$fixed), "intercept"), 1L)
})

test_that("the fixed effects are brms's under every removal", {
  skip_if_not_installed("brms")
  # diag() is not in brms's grammar
  for (s in setdiff(removal_specials, "diag(z | h)")) {
    for (rhs in c("%s - 1", "z + %s + w - 1 + f", "z + %s - (z + 1)",
                  "z * f + %s - f - 1", "%s + z + w - w", "z + %s - %s",
                  "0 + Intercept + %s - z + z")) {
      f <- gsub("%s", s, rhs, fixed = TRUE)
      b <- brms::brmsterms(brms::bf(paste("y ~", f)))$dpars$mu$fe
      tt <- stats::terms(if (is.null(b)) ~ 0 else b)
      labs <- setdiff(attr(tt, "term.labels"), "Intercept")
      int <- if ("Intercept" %in% attr(tt, "term.labels")) 1L else
        attr(tt, "intercept")
      expect_identical(frm_fe(f), list(int = int, labels = labs), label = f)
    }
  }
})

test_that("a fit without an intercept is one, however it is written", {
  set.seed(1)
  d <- data.frame(x = stats::runif(60), z = stats::rnorm(60), h = gl(10, 6))
  d$y <- 3 + d$z + sin(5 * d$x) + stats::rnorm(60, 0, 0.3)
  a <- frm(y ~ z + (1 | h) + s(x) - 1, data = d)
  b <- frm(y ~ 0 + z + (1 | h) + s(x), data = d)
  expect_false("Intercept" %in% rownames(fixef(a)))
  expect_identical(logLik(a), logLik(b))
  # and update() writes its formula with the `- 1` last
  u <- update(frm(y ~ z + s(x), data = d), . ~ . - 1)
  expect_false("Intercept" %in% rownames(fixef(u)))
})
