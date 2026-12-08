# Review of lane compoisk: scaling with the number of random-effect
# levels (observation-level intercept), one arm per process (RV_ARM).
arm <- Sys.getenv("RV_ARM", "after")
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/wt-compoisk-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm", arm, "frmtmb", format(packageVersion("frmtmb")), "at",
    dirname(find.package("frmtmb")), "\n")
el <- function(expr) {
  t0 <- proc.time()[["elapsed"]]
  force(expr)
  proc.time()[["elapsed"]] - t0
}
draw <- function(mu, nu) vapply(mu, function(v) {
  k <- 0:(ceiling(v + 60 * sqrt((v + 1) / nu)) + 60)
  lw <- nu * (k * log(v) - lgamma(k + 1))
  sample(k, 1, prob = exp(lw - max(lw)))
}, 0)
set.seed(808)
for (q in c(500, 1500)) {
  n <- q
  x <- rnorm(n)
  g <- factor(seq_len(n))
  y <- draw(exp(1.5 + 0.3 * x + rnorm(n, 0, 0.3)), 1.5)
  d <- data.frame(x, y, g)
  f <- bf(y ~ x + (1 | g))
  tb <- el(ob <- frm(f, family = "com_poisson", data = d,
                     dry_run = "objective")$obj)
  p <- ob$par
  tf <- el(ob$fn(p))
  tg <- el(ob$gr(p))
  tf2 <- el(ob$fn(p * 1.01))
  tg2 <- el(ob$gr(p * 1.01))
  H <- ob$env$spHess(ob$env$last.par.best, random = TRUE)
  cat(sprintf("q %4d com_poisson: build %.1f s; nnz %d; fn %.2f, %.2f s; gr %.2f, %.2f s\n",
              q, tb, length(H@x), tf, tf2, tg, tg2))
  if (q == 500) {
    fit <- NULL
    tfit <- el(fit <- frm(f, family = "com_poisson", data = d))
    cat(sprintf("q %4d com_poisson fit %.1f s logLik %.8f conv %s\n", q, tfit,
                as.numeric(logLik(fit)), fit$opt$convergence))
  }
  invisible(gc())
}
cat("RV6 DONE\n")
