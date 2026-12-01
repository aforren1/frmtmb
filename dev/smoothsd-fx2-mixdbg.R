# Lane smoothsd, fix round 2: the mixture at y * 1e-3 of
# dev/smoothsd-fx2-dirs.R, where the first smooth's log sd read -0.000 at
# the refit and the run-down start read 22.6 lower: what the refit saw
# and did, with verbose output.
source("dev/smoothsd-common.R")
ns <- asNamespace("frmtmb")
set.seed(3)
n <- 300
x <- runif(n)
z <- runif(n)
e <- rnorm(n, 0, 0.5)
grp <- rbinom(n, 1, 0.5)
em <- rnorm(n, 0, 0.5)
cc <- 1e-3
dm <- data.frame(x, y = (ifelse(grp == 1, 3, -3) + sin(2 * pi * x) + em) * cc)
orig <- ns$smooth_sd_refit
utils::assignInNamespace("smooth_sd_refit", function(fit, control, ...) {
  thp <- which(ns$outer_par_map(fit)$comp == "theta")
  cat("refit in: objective", format(fit$opt$objective, digits = 12),
      "fn(par)", format(fit$obj$fn(fit$opt$par), digits = 12),
      "theta", format(fit$opt$par[thp], digits = 5), "\n")
  r <- orig(fit, control, ...)
  cat("refit out:", if (is.null(r)) "NULL" else
    paste("objective", format(r$objective, digits = 12), "gain",
          format(r$smooth_sd_refit$gain, digits = 6), "theta",
          paste(format(r$par[thp], digits = 5), collapse = " ")), "\n")
  r
}, "frmtmb")
f <- frm(bf(y ~ s(x)) + mixture(gaussian(), gaussian()), data = dm,
         control = frmtmb_control(verbose = TRUE))
cat("final ll", format(as.numeric(logLik(f)), digits = 12), "theta",
    format(f$estimates$theta, digits = 5), "mixture_starts",
    format(unlist(f$opt$mixture_starts), digits = 6), "\n")
