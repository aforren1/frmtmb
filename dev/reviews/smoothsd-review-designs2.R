# Review of lane smoothsd: designs where smooth sds interact (two sds
# that compete for the same signal, a smooth in mu and sigma on one
# covariate, a smooth beside a random effect it is confounded with, a
# factor smooth). Each fit against the many-start reference.
# designs2: adds f11dup (two near-duplicate smooths in sigma) and f11y100.
# Usage: SMOOTHSD_ARM=before|after Rscript <this> design seeds
source("dev/reviews/smoothsd-review-common.R")
a <- commandArgs(TRUE)
id <- a[1]
seeds <- eval(parse(text = a[2]))
rv_design <- function(id, seed) {
  set.seed(seed)
  n <- 200
  switch(id,
    # concurvity: x2 is x1 plus a little noise, linear truth
    concur = {
      x1 <- runif(n); x2 <- x1 + rnorm(n, 0, 0.05)
      d <- data.frame(x1, x2, y = x1 + rnorm(n, 0, 0.5))
      list(fo = bf(y ~ s(x1) + s(x2)), d = d, args = list())
    },
    # the same covariate in mu and sigma, linear mean, constant sigma
    musig = {
      x <- runif(n)
      d <- data.frame(x, y = 0.5 * x + rnorm(n, 0, 0.6))
      list(fo = bf(y ~ s(x), sigma ~ s(x)), d = d, args = list())
    },
    # the same covariate in mu and sigma, wiggly mean, constant sigma
    musig2 = {
      x <- runif(n)
      d <- data.frame(x, y = sin(2 * pi * x) * 0.4 + rnorm(n, 0, 0.6))
      list(fo = bf(y ~ s(x), sigma ~ s(x)), d = d, args = list())
    },
    # a smooth beside a random intercept of a grouping cut from x
    smre = {
      x <- runif(n); g <- factor(cut(x, 10))
      d <- data.frame(x, g, y = 0.5 * x + rnorm(10, 0, 0.2)[g] +
                        rnorm(n, 0, 0.6))
      list(fo = bf(y ~ s(x) + (1 | g)), d = d, args = list())
    },
    # a factor smooth, linear truth in each level
    byfac = {
      x <- runif(n); fac <- factor(sample(c("a", "b", "c"), n, TRUE))
      d <- data.frame(x, fac, y = c(0.3, -0.2, 0.5)[fac] * x +
                        rnorm(n, 0, 0.5))
      list(fo = bf(y ~ fac + s(x, by = fac)), d = d, args = list())
    },
    # the item's design plus a smooth of x1 in sigma as well
    f11b = {
      d <- f11_data(seed)
      list(fo = bf(y ~ s(x1) + s(x2), sigma ~ s(x2)), d = d, args = list())
    },
    # t2 with a linear truth (three penalties)
    t2lin = {
      x <- runif(n); z <- runif(n)
      d <- data.frame(x, z, y = x + z + rnorm(n, 0, 0.5))
      list(fo = bf(y ~ t2(x, z)), d = d, args = list())
    },
    f11dup = {
      d <- f11_data(seed)
      d$x2d <- d$x2 + stats::rnorm(nrow(d), 0, 0.01)
      list(fo = bf(y ~ s(x1), sigma ~ s(x2) + s(x2d)), d = d, args = list())
    },
    f11y100 = {
      d <- f11_data(seed)
      d$y <- d$y * 100
      list(fo = bf(y ~ s(x1), sigma ~ s(x2)), d = d, args = list())
    },
    stop("unknown design ", id))
}
for (seed in seeds) {
  ds <- rv_design(id, seed)
  t0 <- proc.time()[["elapsed"]]
  r0 <- tt(do.call(frm, c(list(ds$fo, data = ds$d), ds$args)))
  t0 <- proc.time()[["elapsed"]] - t0
  if (iserr(r0)) { cat("design", id, "seed", seed, "ERROR", r0$msg, "\n"); next }
  th <- r0$estimates$theta
  ref <- ref_ll(ds$fo, ds$d, ds$args, th)
  ss <- r0$opt$smooth_sd_refit
  cat(sprintf(paste0("design %s seed %d ll %.6f code %s t %.2f warn %s ",
                     "theta %s ref %.6f (%s) gap %.6f refit %s\n"),
              id, seed, llv(r0), r0$opt$convergence, t0, wsum(r0),
              paste(sprintf("%.3f", th), collapse = " "), ref,
              attr(ref, "from"), llv(r0) - ref,
              if (is.null(ss)) "-" else paste(format(unlist(ss), digits = 4),
                                               collapse = " ")))
}
