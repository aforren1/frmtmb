# bf(y ~ s(x1), sigma ~ s(x2)) on the F11 data, seed 46: a design case of
# smooth_sd_refit(), the converse: without that refit the fit stops with
# the sd of sigma's s(x2) at its boundary (exp(-9.9)), 0.110 below a
# maximum with it inside, at code 0 and in silence (lane smoothsd).
case <- list(
  id = "c-ssr-f11-s46",
  kind = "CONTROL",
  source = paste(
    "smooth_sd_refit()'s design case (R/fit-smooth-sd.R roxygen; commit",
    "d3b80d43, dev/smoothsd-f11.R and dev/smoothsd-common.R f11_data()):",
    "seed 46, 0.109587 short with the refit absent (the review of lane smoothsd, dev/reviews/smoothsd-review-s46.R)"),
  mechanism = "none",
  family_group = "gaussian",
  extension = "core",
  re = "smooth x2 (mu, sigma)",
  method = "ML",
  packages = character(0),
  seed = 46L,
  data = function(seed) {
    # f11_data() of dev/smoothsd-common.R (d3b80d43), as test-smooth-sd-
    # refit.R's ssr_data(): mgcv's gamSim(6) plus 20 group shifts
    set.seed(seed)
    d <- NULL
    utils::capture.output(d <- suppressMessages(
      mgcv::gamSim(eg = 6, n = 200, verbose = FALSE)))
    d$z <- stats::runif(nrow(d))
    d$g <- factor(sample(c("a", "b", "c"), nrow(d), TRUE))
    d$g8 <- factor(sample(letters[1:8], nrow(d), TRUE))
    d$gr <- factor(rep(1:20, length.out = nrow(d)))
    d$y <- d$y + 0.6 * stats::rnorm(20)[d$gr]
    d[c("y", "x1", "x2")]
  },
  fit = function(d, ...) frm(bf(y ~ s(x1), sigma ~ s(x2)), data = d, ...)
)
