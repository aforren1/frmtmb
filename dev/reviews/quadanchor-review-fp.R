# Review of lane quadanchor: the guard's absent case. Quadrature fits of
# ordinary families whose variance component is zero or small, where a
# rule may fail to tape at the estimate for a reason other than a
# skew normal's walls. Per fit: warning classes, logLik, and the exact
# marginal log-likelihood at the estimate (integrate() per group).
#   Rscript quadanchor-review-fp.R <lib|base> <out.rds>
a <- commandArgs(TRUE)
lib <- "C:/Users/adf44/source/r/wt-quadanchor-lib"
.libPaths(c(if (a[1] == "lib") lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "\n")
exact <- function(f, d, fam) {
  b <- f$opt$par[names(f$opt$par) == "beta"]
  th <- f$opt$par[names(f$opt$par) == "theta"]
  sdg <- exp(th[1])
  eta0 <- b[1] + b[2] * d$x
  sig <- if (fam == "gaussian") exp(f$opt$par[names(f$opt$par) == "betad"][1])
  tot <- 0
  for (g in levels(d$g)) {
    i <- which(d$g == g)
    lf <- function(u) {
      vapply(u, function(uu) {
        e <- eta0[i] + uu
        sum(switch(fam,
          poisson = stats::dpois(d$y[i], exp(e), log = TRUE),
          binomial = stats::dbinom(d$y[i], 1, stats::plogis(e), log = TRUE),
          gaussian = stats::dnorm(d$y[i], e, sig, log = TRUE)))
      }, 0) + stats::dnorm(u, 0, sdg, log = TRUE)
    }
    if (sdg < 1e-8) {
      tot <- tot + lf(0) - stats::dnorm(0, 0, sdg, log = TRUE)
      next
    }
    m <- lf(0)
    r <- stats::integrate(function(u) exp(lf(u) - m), -12 * sdg, 12 * sdg,
                          rel.tol = 1e-12, subdivisions = 2000L)
    tot <- tot + m + log(r$value)
  }
  tot
}
out <- list()
for (fam in c("poisson", "binomial", "gaussian")) {
  for (sd_true in c(0, 0.05)) {
    for (s in 1:8) {
      set.seed(100 * s + round(100 * sd_true))
      d <- data.frame(x = stats::rnorm(100), g = factor(rep(1:20, each = 5)))
      eta <- 0.3 + 0.5 * d$x + stats::rnorm(20, 0, sd_true)[d$g]
      d$y <- switch(fam,
        poisson = stats::rpois(100, exp(eta)),
        binomial = stats::rbinom(100, 1, stats::plogis(eta)),
        gaussian = eta + stats::rnorm(100))
      ff <- switch(fam, poisson = poisson(), binomial = bernoulli(),
                   gaussian = gaussian())
      w <- character()
      f <- tryCatch(withCallingHandlers(
        frm(y ~ x + (1 | g), family = ff, data = d, quadrature = TRUE),
        warning = function(x) {
          w <<- c(w, class(x)[1])
          invokeRestart("muffleWarning")
        }, message = function(x) invokeRestart("muffleMessage")),
        error = function(e) e)
      if (inherits(f, "error")) {
        cat(sprintf("FP %s sd %.2f seed %d ERROR %s\n", fam, sd_true, s,
                    substr(conditionMessage(f), 1, 80)))
        next
      }
      ll <- as.numeric(logLik(f))
      ex <- tryCatch(exact(f, d, fam), error = function(e) NA_real_)
      sdg <- exp(f$opt$par[names(f$opt$par) == "theta"][1])
      cat(sprintf("FP %s sd %.2f seed %d ll %.8f exact %.8f diff %.2e sdhat %.3g code %d warn %s\n",
                  fam, sd_true, s, ll, ex, ll - ex, sdg, f$opt$convergence,
                  if (length(w)) paste(unique(w), collapse = ",") else "none"))
      out[[paste(fam, sd_true, s)]] <- list(ll = ll, ex = ex, w = w,
                                            par = f$opt$par)
    }
  }
}
saveRDS(out, a[2])
cat("END\n")
