# The test-weights-unbounded.R pin "expect_true(all(grepl(olre, r1$warns)))"
# (sigma ~ 1 + fac, weights 0.8 / 1.05 by cell, a normal(0, 1) prior on
# the Intercept): its warnings, level and reasons on an arm (OLRE_ARM),
# the weights' sum against the rows in each cell, and the profile of the
# fit's own objective over the observation-level sd.
source("C:/Users/adf44/source/r/frmtmb-wt-olre/dev/olre-hdr.R")
source("C:/Users/adf44/source/r/frmtmb-wt-olre/dev/olre-lib.R")
olre <- "gives every observation its own random effect"
set.seed(20261111)
dc <- data.frame(obs = factor(seq_len(80)), x = stats::rnorm(80),
                 fac = factor(rep(c("a", "b"), 40)))
dc$y <- 0.5 + 0.4 * dc$x +
  stats::rnorm(80, 0, ifelse(dc$fac == "a", 0.6, 1.2))
dc$w <- ifelse(dc$fac == "a", 0.8, 1.05)
for (lv in levels(dc$fac)) {
  i <- dc$fac == lv
  cat(sprintf("cell %s: rows %d, sum(w) %.2f, sum(1 - w) %.2f\n", lv, sum(i),
              sum(dc$w[i]), sum(1 - dc$w[i])))
}
fc <- bf(y | weights(w) ~ x + (1 | obs), sigma ~ 1 + fac)
pr <- set_prior("normal(0, 1)", class = "Intercept", dpar = "sigma")
r <- olre_run(frm(fc, family = gaussian(), data = dc, prior = pr))
cat("warnings:", length(r$w), "\n")
for (x in r$w) cat("  W:", substr(gsub("\n", " ", x), 1, 150), "\n")
olre_show("pin fit", r)
# the fit's own objective (negative log posterior, Laplace over the
# effects) profiled over the observation-level sd: theta (its log) held
# at log(tau), the other outer parameters refit from three starts
if (!inherits(r$fit, "error")) {
  f <- r$fit
  th <- olre_tab(f)
  it <- which(startsWith(th$key, "theta:"))
  stopifnot(length(it) == 1L)
  p0 <- f$opt$par
  cat(sprintf("fit: theta %.4f (tau %.4g), objective %.6f\n", p0[it], exp(p0[it]),
              f$opt$objective))
  fn <- function(q, t) {
    p <- p0; p[-it] <- q; p[it] <- log(t)
    v <- f$obj$fn(p)
    if (is.finite(v)) v else 1e10
  }
  for (tau in c(0.001, 0.01, 0.1, 0.2, 0.35, 0.5, 0.7)) {
    best <- Inf
    for (s in list(p0[-it], p0[-it] * 0.5, p0[-it] + 0.2)) {
      o <- tryCatch(stats::nlminb(s, fn, t = tau), error = function(e) NULL)
      if (!is.null(o) && o$objective < best) best <- o$objective
    }
    cat(sprintf("PROFILE tau %.3f: -objective %.4f\n", tau, -best))
  }
}
