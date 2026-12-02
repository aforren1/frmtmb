# influence()'s deletion refits keep a gp() term's scale from the fit
# (R/frame.R gp_map_of()): the largest distance between positions, and the
# approximate field's center and boundary. From the kept rows they moved,
# and a deletion held a change of basis. The reference is the fit with the
# deleted row's weight 0, whose frame has the full data's scale.
# Numbers in dev/gp-findings.md, 6195.

gpi_data <- function() {
  set.seed(6195)
  d <- data.frame(x = sort(stats::runif(30, 0, 10)))
  d$y <- sin(d$x) + 0.3 * stats::rnorm(30)
  d$w <- 1
  d
}

test_that("a deletion refit keeps an approximate field's basis", {
  skip_on_cran()
  d <- gpi_data()
  fit <- frm(bf(y ~ gp(x, k = 10)), data = d, family = gaussian())
  inf <- influence(fit)
  vec <- function(f) {
    c(frmtmb:::interop_coef_vector(f, simplex = FALSE), f$estimates$theta)
  }
  st <- list(beta = fit$estimates$beta, betad = fit$estimates$betad,
             theta = fit$estimates$theta)
  # the row at the largest x sets the scale, so its deletion moves it
  i <- nrow(d)
  di <- d
  di$w[i] <- 0
  held <- vec(frm(bf(y | weights(w) ~ gp(x, k = 10)), data = di,
                  family = gaussian(), start = st))
  fresh <- vec(frm(bf(y ~ gp(x, k = 10)), data = d[-i, ],
                   family = gaussian(), start = st))
  got <- c(inf$fixed[i, ], inf$theta[i, ])
  expect_length(got, length(held))
  # the held scale's refit, against how far the rebuilt basis moves it
  expect_lt(max(abs(got - held)), 1e-3 * max(abs(fresh - held)))
})

test_that("a deletion refit keeps an exact field's scale", {
  d <- gpi_data()
  fit <- frm(bf(y ~ gp(x)), data = d, family = gaussian())
  ns <- asNamespace("frmtmb")
  gm <- ns$gp_map_of(fit$frame)
  fr <- ns$assemble_frame(fit$spec, d[-nrow(d), ], gp_map = gm)
  bk0 <- Filter(function(b) identical(b$covstruct, "gp"),
                fit$frame$re_blocks)[[1L]]
  bk1 <- Filter(function(b) identical(b$covstruct, "gp"),
                fr$re_blocks)[[1L]]
  expect_identical(bk1$gp_lscale_div, bk0$gp_lscale_div)
  # without the map the kept rows set it, as a fresh fit's frame does
  fr2 <- ns$assemble_frame(fit$spec, d[-nrow(d), ])
  bk2 <- Filter(function(b) identical(b$covstruct, "gp"),
                fr2$re_blocks)[[1L]]
  expect_lt(bk2$gp_lscale_div, bk0$gp_lscale_div)
})
