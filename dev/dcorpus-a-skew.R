# Scratch (lane dcorpus, helper a): the 'tri' group of
# dev/review-fitedge-nl.R (c5198119): skew_normal with mu, sigma and alpha
# bodies, gen(seed * 100 + 7, slope), seeds 1 to 4, slopes +-0.6; the
# default fit against the best of 8 random starts.
source("dev/fitcorpus/lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
gen <- function(seed, slope) {
  set.seed(seed); n <- 300
  d <- data.frame(x = round(rnorm(n), 3), z = round(rnorm(n), 3),
                  w = round(rnorm(n), 3))
  lat <- 1.5 * exp(slope * d$x) + 0.3 * d$z
  d$yo <- ordered(cut(lat * exp(0.3 * d$z) + rlogis(n),
                      c(-Inf, 0.5, 1.5, 3, Inf), labels = 1:4))
  d$yg <- lat + rnorm(n, 0, 0.5 * exp(0.4 * d$z))
  d$ys <- lat + 0.5 * exp(0.3 * d$z) * (rexp(n) - 1) * (1 + 0.5 * (d$w > 0))
  d
}
bodies <- c(exp = "b1 * exp(b2 * x)", sat = "b1 * (1 - exp(-b2 * x))")
a <- commandArgs(TRUE)
which_b <- if (length(a)) a[1] else names(bodies)
for (seed in 1:4) for (slope in c(0.6, -0.6)) for (bn in which_b) {
  d <- gen(seed * 100 + 7, slope)
  f <- bf(ys ~ 1) + nlf(as.formula(paste("mu ~", bodies[[bn]]))) +
    nlf(sigma ~ s0 + s1 * s2 * z) + nlf(alpha ~ a1 * a2 * w) +
    lf(b1 ~ 1) + lf(b2 ~ 1) + lf(s0 ~ 1) + lf(s1 ~ 1) + lf(s2 ~ 1) +
    lf(a1 ~ 1) + lf(a2 ~ 1)
  t0 <- proc.time()[[3]]
  cap <- fc_capture(frm(f, family = skew_normal(), data = d))
  t1 <- proc.time()[[3]] - t0
  fit <- cap$value
  ll <- if (inherits(fit, "error")) NA else as.numeric(logLik(fit))
  set.seed(seed * 13 + 5)
  best <- -Inf
  for (i in 1:8) {
    st <- list(beta = rnorm(2), betad = rnorm(5))
    r <- tryCatch(suppressWarnings(suppressMessages(frm(f,
      family = skew_normal(), data = d, start = st))),
      error = function(e) NULL)
    if (!is.null(r)) best <- max(best, as.numeric(logLik(r)))
  }
  cat(sprintf(paste("%s seed %d slope %+.1f: ll %.4f conv %s best8 %.4f",
                    "short %.3f t %.1f | %s\n"),
              bn, seed, slope, ll,
              if (inherits(fit, "error")) "ERR" else fit$opt$convergence,
              best, best - ll, t1, paste(unique(cap$wcls), collapse = ";")))
}
