# Two or more group-level coefficients per level in an ordinal mixture,
# which the Laplace approximation cannot fit (R/mixture-laplace.R).

mix_slope_data <- function() {
  set.seed(4)
  d <- data.frame(x = stats::rnorm(200), g = factor(rep(1:10, 20)),
                  f = factor(rep(1:2, 100)))
  d$y <- ordered(sample(1:4, 200, TRUE))
  d$v <- stats::rnorm(200) + 3 * (stats::runif(200) < 0.4)
  d
}

test_that("a slope beside the intercept of an ordinal mixture is refused", {
  d <- mix_slope_data()
  fam <- mixture(cumulative(), cumulative())
  for (fo in list(bf(y ~ x + (1 + x | g)), bf(y ~ x + (1 + x || g)),
                  bf(y ~ x + (1 | g) + (0 + x | g)), bf(y ~ (0 + f | g)),
                  bf(y ~ x, mu2 ~ x + (1 + x | g)))) {
    expect_error(frm(fo, data = d, family = fam), "Use a random intercept",
                 class = "frmtmb_mixture_slopes")
  }
  expect_error(frm(bf(y ~ x + (1 + x | g)), data = d,
                   family = mixture(sratio(), cumulative())),
               class = "frmtmb_mixture_slopes")
  # a category-specific term has one coefficient per threshold, and each
  # term is named as it was written
  sr <- mixture(sratio(), sratio())
  expect_error(frm(bf(y ~ x + (cs(1) | g)), data = d, family = sr),
               "`(cs(1) | g)`", fixed = TRUE, class = "frmtmb_mixture_slopes")
  expect_error(frm(bf(y ~ x, mu2 ~ (1 + x || g)), data = d, family = sr),
               "`(1 + x || g)`", fixed = TRUE, class = "frmtmb_mixture_slopes")
})

test_that("the refusal is of that model alone", {
  d <- mix_slope_data()
  fam <- mixture(cumulative(), cumulative())
  asm <- function(fo, family) {
    suppressWarnings(frm(fo, data = d, family = family,
                         dry_run = "objective"))
  }
  # what frm_sample() reads is assembled
  expect_false(is.null(asm(bf(y ~ x + (1 + x | g)), fam)))
  # one coefficient per level, another family, and one component alone
  fine <- function(fo, family) {
    r <- tryCatch(suppressMessages(suppressWarnings(
      frm(fo, data = d, family = family))), error = identity)
    expect_false(inherits(r, "frmtmb_mixture_slopes"))
  }
  fine(bf(y ~ x + (1 | g)), fam)
  fine(bf(v ~ x + (1 + x | g)), mixture(gaussian(), gaussian()))
  fine(bf(y ~ x + (1 + x | g)), cumulative())
})
