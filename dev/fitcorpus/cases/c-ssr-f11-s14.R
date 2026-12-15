# bf(y ~ s(x1), sigma ~ s(x2)) on the F11 data, seed 14: a design case of
# smooth_sd_refit(). Without that refit the fit stops with the sd of
# sigma's s(x2) inside (exp(0.26)), 0.589 below the maximum at its
# boundary, at code 0 and in silence (lane smoothsd, 0.84.0).
case <- list(
  id = "c-ssr-f11-s14",
  kind = "CONTROL",
  source = paste(
    "smooth_sd_refit()'s design case (R/fit-smooth-sd.R roxygen; commit",
    "d3b80d43, dev/smoothsd-f11.R and dev/smoothsd-common.R f11_data()):",
    "seed 14, 0.589451 short on 0.84.0 with the refit absent"),
  mechanism = "none",
  family_group = "gaussian",
  extension = "core",
  re = "smooth x2 (mu, sigma)",
  method = "ML",
  packages = character(0),
  seed = 14L,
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
