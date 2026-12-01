# Lane quadanchor, fix round 3: short check 2's finite-design draws
# (dev/reviews/quadanchor-short2-finite.R: WEAK's layout, 10 groups of 5,
# group sd 1.5, true alpha <alphas>, seeds <seeds>), fitted from alpha's
# stall with quadrature = TRUE. Per fit: alpha, the reported and exact
# log-likelihood (the review's method B,
# dev/reviews/quadanchor-review-exact.R), the exact half-normal limit of
# alpha's sign with the other parameters re-optimized (Nelder-Mead, as the
# review; only where |alpha| ends above 30 or below 0.05), code, the
# escape record, time and warning classes.
#   Rscript dev/quadanchor-finite.R <lib|base> <alphas> <seeds> [nolimit]
a <- commandArgs(TRUE)
lib <- "C:/Users/adf44/source/r/wt-quadanchor-lib"
.libPaths(c(if (a[1] == "lib") lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "\n")
src <- readLines("dev/reviews/quadanchor-review-exact.R")
eval(parse(text = src[seq_len(grep("^if \\(mode == \"fits\"\\)", src) - 1L)]
           [-(1:grep("^mode <- ", src))]))
sn <- function(n, alpha) {
  dl <- alpha / sqrt(1 + alpha^2)
  dl * (abs(stats::rnorm(n)) - sqrt(2 / pi)) +
    sqrt(1 - dl^2) * stats::rnorm(n)
}
alphas <- eval(parse(text = a[2]))
seeds <- eval(parse(text = a[3]))
do_lim <- !identical(a[4], "nolimit")
fo <- bf(y ~ x + (1 | g), sigma ~ 1, alpha ~ 1)
for (al in alphas) for (s in seeds) {
  set.seed(9000 + 100 * al + s)
  d <- data.frame(x = stats::rnorm(50), g = factor(rep(1:10, each = 5)))
  d$y <- 0.5 * d$x + stats::rnorm(10, 0, 1.5)[d$g] + sn(50, al)
  w <- character()
  t0 <- proc.time()[["elapsed"]]
  f <- withCallingHandlers(
    frm(fo, family = skew_normal(), data = d, quadrature = TRUE,
        start = list(betad = c(0, 0))),
    warning = function(x) {
      w <<- c(w, class(x)[1])
      invokeRestart("muffleWarning")
    }, message = function(x) invokeRestart("muffleMessage"))
  tm <- proc.time()[["elapsed"]] - t0
  p <- f$opt$par
  ia <- length(p) - 1L
  ex <- exact(p, d, "B")
  lim <- NA_real_
  if (do_lim && (abs(p[[ia]]) > 30 || abs(p[[ia]]) < 0.05)) {
    free <- setdiff(seq_along(p), ia)
    sgn <- if (p[[ia]] < 0) -1 else 1
    fl <- function(q) {
      pp <- p
      pp[free] <- q
      -exact(pp, d, "A", alpha = sgn * Inf)
    }
    lim <- -stats::optim(p[free], fl, method = "Nelder-Mead",
                         control = list(reltol = 1e-12, maxit = 2000))$value
  }
  esc <- f$opt$stationary_escape
  cat(sprintf(paste0("FIN alpha_true %g seed %d alpha %.5g ll %.6f exact %.6f",
                     " limit %.6f short %.2e code %d time %.1f esc %s warn %s\n"),
              al, s, p[[ia]], as.numeric(logLik(f)), ex, lim, lim - ex,
              f$opt$convergence, tm,
              if (is.null(esc)) "none" else
                paste(names(esc), format(esc, digits = 3), collapse = " "),
              if (length(w)) paste(unique(w), collapse = ",") else "none"))
}
cat("END\n")
