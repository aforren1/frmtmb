# Lane routeb: the case sets, sourced by dev/routeb-ms.R.
# "bnd": a random slope proportional to its intercept on a year column
#   (dev/slopes2-bnd.R), a true correlation of 1 in the centered
#   coordinates.
# "oos": the 22 out-of-sample designs of dev/slopes2-designs.R.
# "smooth": a flat s(w) beside a year slope (the release review of 0.85.0,
#   part C of its probe), x = 2000 + 0.03 z (seeds 1 to 4) and 2000 + 0.1 z
#   (seeds 11 to 14).
# "prior": `y ~ x + (1 + x | g)`, x = 2000 + s z, a normal() prior on the
#   slope's coefficient or a student_t() prior on its sd (the third
#   re-review of lane slopecenter, part B); seed = 100 * k + i, k the
#   column's spread (1: 3, 2: 0.3, 3: 0.03) and i the prior (1 to 6).
# Each entry: data(seed), form, family, lme4 (whether lmer fits the same
# model), and for "prior" the prior builder prior(scale_mult).
source("dev/slopes2-designs.R")
bnd_data <- function(seed) {
  set.seed(seed)
  g <- factor(rep(1:20, each = 15))
  z <- stats::rnorm(300)
  b0 <- stats::rnorm(20, 0, 0.6)
  data.frame(g = g, x = 2000 + 3 * z,
             y = 0.5 + b0[g] + 0.5 * b0[g] * z + 0.3 * z + stats::rnorm(300))
}
smooth_data <- function(seed) {
  s <- if (seed >= 10) 0.1 else 0.03
  set.seed(seed)
  n_g <- 20
  per <- 15
  g <- factor(rep(seq_len(n_g), each = per))
  n <- n_g * per
  z <- stats::rnorm(n)
  eta <- 0.5 + stats::rnorm(n_g, 0, 0.5)[g] +
    stats::rnorm(n_g, 0, 0.5)[g] * z + 0.3 * z
  d <- data.frame(g = g, x = 2000 + s * z, y = eta + stats::rnorm(n))
  set.seed(100 + seed)
  d$w <- stats::runif(nrow(d))
  d
}
prior_data <- function(seed) {
  s <- c(3, 0.3, 0.03)[seed %/% 100]
  set.seed(11)
  g <- factor(rep(1:24, each = 15))
  n <- length(g)
  z <- rnorm(n)
  z2 <- rnorm(n)
  b0 <- rnorm(24, 0, 0.6)
  b1 <- rnorm(24, 0, 0.4)
  d <- data.frame(g = g, x = 2000 + s * z, x2 = 100 + 2 * z2)
  d$y <- 0.5 + b0[g] + (0.3 + b1[g]) * z + rnorm(n)
  d
}
prior_spec <- function(seed) {
  list(list("b", 100), list("b", 0.1), list("b", 0.01),
       list("sd", 1), list("sd", 0.05), list("sd", 0.005))[[seed %% 100]]
}
# the prior of case `seed` on a column divided by `m` (the twin's scale)
prior_of <- function(seed, m = 1) {
  pp <- prior_spec(seed)
  if (pp[[1]] == "b") {
    set_prior(sprintf("normal(0, %.17g)", pp[[2]] * m), class = "b",
              coef = "x")
  } else {
    set_prior(sprintf("student_t(3, 0, %.17g)", pp[[2]] * m), class = "sd",
              group = "g", coef = "x")
  }
}
# the log prior density of case `seed` in the raw column's units, at the
# slope's coefficient `b` and sd `sd` (both in those units); an sd's on the
# log sd scale, as the fit's objective carries it (its value less logLik()
# moved by log(sd) between two fits; dev/routeb-priorobj.R)
prior_logdens <- function(seed, b, sd) {
  pp <- prior_spec(seed)
  if (pp[[1]] == "b") {
    stats::dnorm(b, 0, pp[[2]], log = TRUE)
  } else {
    log(2) + stats::dt(sd / pp[[2]], 3, log = TRUE) - log(pp[[2]]) + log(sd)
  }
}
lme4_ok <- c("two_slopes", "two_slopes_b",
             "nested_year", "outlier_dose", "year_zero30", "fac_year",
             "fac_dose", "diag_year", "year_x")
case_set <- function(set) {
  if (set == "bnd") {
    return(list(bnd = list(data = bnd_data, form = y ~ 1 + (1 + x | g),
                           family = gaussian(), lme4 = TRUE)))
  }
  if (set == "smooth") {
    return(list(smooth = list(data = smooth_data,
                              form = y ~ s(w) + x + (1 + x | g),
                              family = gaussian(), lme4 = FALSE)))
  }
  if (set == "prior") {
    return(list(prior = list(data = prior_data,
                             form = y ~ x + (1 + x | g),
                             family = gaussian(), lme4 = FALSE,
                             prior = TRUE)))
  }
  out <- designs
  for (nm in names(out)) {
    out[[nm]]$lme4 <- nm %in% lme4_ok
  }
  out
}
