# y ~ s(x) + (1 | g) with g = cut(x, 10), seed 20: a design case of
# smooth_sd_refit(), the converse. Without that refit the fit stops with
# the smooth's sd at its boundary (exp(-10.5)), 0.092 below the maximum,
# which has the smooth inside and the group's sd at zero, at code 0 and in
# silence (the review of lane smoothsd).
case <- list(
  id = "c-ssr-smre-s20",
  kind = "CONTROL",
  source = paste(
    "smooth_sd_refit()'s design case (R/fit-smooth-sd.R roxygen; commit",
    "d3b80d43, dev/reviews/smoothsd-review-designs.R design smre): seed",
    "20, 0.092167 short with the refit absent"),
  mechanism = "none",
  family_group = "gaussian",
  extension = "core",
  re = "smooth + intercept (groups cut from x)",
  method = "ML",
  packages = character(0),
  seed = 20L,
  data = function(seed) {
    set.seed(seed)
    n <- 200
    x <- stats::runif(n)
    g <- factor(cut(x, 10))
    data.frame(x, g, y = 0.5 * x + stats::rnorm(10, 0, 0.2)[g] +
                 stats::rnorm(n, 0, 0.6))
  },
  fit = function(d, ...) frm(bf(y ~ s(x) + (1 | g)), data = d, ...)
)
