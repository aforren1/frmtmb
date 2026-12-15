# Lane certlow item 9: does a log-likelihood above 0 on discrete responses
# (frmtmb_discrete_loglik) mark a point that is not the maximum?
# Two custom poisson families whose log-likelihood reads above 0:
#   A: lgamma(y + 1) dropped (a constant), the density otherwise exact;
#   B: lgamma(y + 1) dropped and log(mu) read through (mu + K) - K, K =
#      1e15, which rounds mu to a multiple of 0.125 inside a nonlinear
#      function (digits lost in a way that depends on the parameter);
#   C: as B without the dropped constant (digits lost, value below 0).
# Each against the built-in poisson(): the shift of the coefficients in
# units of their standard errors, the warning, and the level.
# Usage: Rscript dev/certlow-p9.R <before|after>
source("dev/certlow-head.R")
fam <- function(name, lpdf) {
  custom_family(name, dpars = "mu", links = list(mu = "log"), lpdf = lpdf,
                init_dpars = list(mu = function(y, aterms) mean(y) + 0.1),
                type = "discrete",
                post = list(mean_fn = function(dpars, aterms) dpars$mu),
                sim = function(dpars, aterms, n) stats::rpois(n, dpars$mu))
}
fA <- fam("poisA", function(y, dpars, aterms) {
  y * log(dpars$mu) - dpars$mu
})
fB <- fam("poisB", function(y, dpars, aterms) {
  y * log((dpars$mu + 1e15) - 1e15) - dpars$mu
})
fC <- fam("poisC", function(y, dpars, aterms) {
  y * log((dpars$mu + 1e15) - 1e15) - dpars$mu - lgamma(y + 1)
})
for (seed in 1:5) {
  set.seed(seed)
  d <- data.frame(x = stats::rnorm(200))
  d$y <- stats::rpois(200, exp(2.5 + 0.3 * d$x))
  ref <- frm(y ~ x, data = d, family = poisson())
  b0 <- fixef(ref)[, "Estimate"]
  se0 <- fixef(ref)[, "Est.Error"]
  for (nm in c("A", "B", "C")) {
    w <- character(0)
    fit <- withCallingHandlers(
      frm(bf(y ~ x) + list(A = fA, B = fB, C = fC)[[nm]], data = d),
      warning = function(cnd) {
        w <<- c(w, paste(class(cnd)[1], substr(conditionMessage(cnd), 1, 40)))
        invokeRestart("muffleWarning")
      })
    b <- fixef(fit)[, "Estimate"]
    cat(sprintf("seed %d %s ll %10.4g level %-12s shift/SE %s | warnings: %s\n",
                seed, nm, as.numeric(logLik(fit)), fit$cert$level,
                paste(signif(abs(b - b0) / se0, 3), collapse = " "),
                if (length(w)) paste(unique(w), collapse = " / ") else "none"))
  }
}
cat("P9 DONE\n")
