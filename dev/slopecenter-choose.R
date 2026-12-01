# Lane slopecenter, fix round 1, review finding F2: autoscale_choose()
# no longer counts the plain fit's own non-convergence warnings for it.
# Re-measured on the cases the rule was built for:
#   sep: a separated bernoulli fit, yb ~ z + x with x on 1e-4
#        (tests/testthat/test-predfix.R's design), seeds 501 to 530;
#        the default must warn at least as often as autoscale = FALSE;
#   skew: skew_normal with alpha on a 1e-6 to 5.4e-4 column
#        (dev/predfix-p2-skewwarn.R's grid, 3 forms x 12 seeds x 3
#        scales); the default's log-likelihood against FALSE's, and
#        where it warns less;
#   quad: y ~ x + I(x^2) + (1 + x | g), x = 2000 + 3 z, seeds 7 to 9.
# Usage: Rscript dev/slopecenter-choose.R <before|after>
arm <- commandArgs(TRUE)[1]
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), "\n")
run <- function(expr) {
  w <- character(0)
  f <- withCallingHandlers(tryCatch(expr, error = function(e) e),
    warning = function(x) {
      w <<- c(w, conditionMessage(x))
      invokeRestart("muffleWarning")
    }, message = function(m) invokeRestart("muffleMessage"))
  if (inherits(f, "error")) return(list(ll = NA, w = w, par = NULL, err = TRUE))
  list(ll = as.numeric(logLik(f)), w = w, par = f$opt$par, err = FALSE)
}
n_sep <- c(fits = 0, fewer = 0, same_par = 0, err = 0)
for (seed in 501:530) {
  set.seed(seed)
  d <- data.frame(x = stats::rnorm(240) * 1e-4, z = stats::rnorm(240))
  d$yb <- as.integer(d$z > 0)
  a <- run(frm(yb ~ z + x, family = bernoulli(), data = d))
  b <- run(frm(yb ~ z + x, family = bernoulli(), data = d,
               control = frmtmb_control(autoscale = FALSE)))
  n_sep["fits"] <- n_sep["fits"] + 1
  n_sep["err"] <- n_sep["err"] + (a$err || b$err)
  n_sep["fewer"] <- n_sep["fewer"] + (length(a$w) < length(b$w))
  n_sep["same_par"] <- n_sep["same_par"] + identical(a$par, b$par)
}
cat("sep:", paste(names(n_sep), n_sep, sep = "=", collapse = " "), "\n")
mk <- function(seed, s, n = 250) {
  set.seed(seed)
  xs <- -abs(rnorm(n)) * 3
  yy <- xs + (abs(rnorm(n)) - sqrt(2 / pi)) * 1.5 + rnorm(n, 0, 0.3)
  data.frame(y = yy, xs = xs * s, xr = xs)
}
fos <- list(alpha0 = bf(y ~ xr, sigma ~ 1, alpha ~ 0 + xs),
            alpha1 = bf(y ~ xr, sigma ~ 1, alpha ~ xs),
            mu = bf(y ~ xs, sigma ~ 1, alpha ~ 1))
rows <- list()
for (nm in names(fos)) for (seed in 1:12) for (s in c(5.4e-4, 2e-4, 1e-6)) {
  d <- mk(seed, s)
  a <- run(frm(fos[[nm]], family = skew_normal(), data = d))
  b <- run(frm(fos[[nm]], family = skew_normal(), data = d,
               control = frmtmb_control(autoscale = FALSE)))
  rows[[length(rows) + 1L]] <- data.frame(form = nm, seed = seed, s = s,
    ll_D = a$ll, ll_F = b$ll, w_D = length(a$w), w_F = length(b$w))
}
sk <- do.call(rbind, rows)
cat(sprintf(paste0("skew: fits %d ; default below FALSE by > 1e-6: %d ;",
                   " default above FALSE by > 1e-6: %d ; default warns",
                   " less: %d ; more: %d ; default warnings total %d\n"),
            nrow(sk), sum(sk$ll_D < sk$ll_F - 1e-6, na.rm = TRUE),
            sum(sk$ll_D > sk$ll_F + 1e-6, na.rm = TRUE),
            sum(sk$w_D < sk$w_F), sum(sk$w_D > sk$w_F), sum(sk$w_D)))
print(sk[sk$ll_D < sk$ll_F - 1e-6 | sk$w_D != sk$w_F, ], digits = 10,
      row.names = FALSE)
for (seed in 7:9) {
  set.seed(seed)
  g <- factor(rep(1:20, each = 15))
  z <- rnorm(300)
  eta <- 0.5 + rnorm(20, 0, 0.5)[g] + rnorm(20, 0, 0.5)[g] * z + 0.3 * z
  d <- data.frame(g = g, x = 2000 + 3 * z, y = eta + rnorm(300))
  dz <- d
  dz$x <- (d$x - mean(d$x)) / sd(d$x)
  fo <- y ~ x + I(x^2) + (1 + x | g)
  lz <- as.numeric(logLik(frm(fo, data = dz)))
  a <- run(frm(fo, data = d))
  b <- run(frm(fo, data = d, control = frmtmb_control(autoscale = FALSE)))
  cat(sprintf("quad seed %d: default - twin %.3g (%d warnings) ; FALSE - twin %.3g (%d warnings)\n",
              seed, a$ll - lz, length(a$w), b$ll - lz, length(b$w)))
}
cat("DONE\n")
