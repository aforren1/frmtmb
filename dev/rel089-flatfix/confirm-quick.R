# rel089 flat fix: the objective route on test-se-reparam.R's nonlinear
# body and on the probe6 / poisson two-count fits, with the route's
# evaluations and time.
#   Rscript dev/rel089-flatfix/confirm-quick.R > dev/rel089-flatfix/confirm-quick.log
.libPaths(c("C:/Users/adf44/source/r/rellib-r30",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
q <- function(expr) withCallingHandlers(expr,
  warning = function(w) invokeRestart("muffleWarning"),
  message = function(m) invokeRestart("muffleMessage"))
show <- function(lab, fit) {
  fl <- fit$cert$evidence$flat
  r <- ns$cert_flat_check(fit)
  cat(sprintf("%s: level %s | wired flat %s ratio %.4g coords %s secs %.3g evals %s | again: flat %s ratio %.4g coords %s evals %s\n",
              lab, fit$cert$level, fl$flat, fl$ratio, fl$coords, fl$seconds,
              format(attr(fl, "evals") %||% NA), r$flat, r$ratio, r$coords,
              format(attr(r, "evals") %||% NA)))
}
`%||%` <- function(a, b) if (is.null(a)) b else a
for (seed in c(2, 1)) {
  set.seed(seed)
  n <- 2000
  d <- data.frame(x = stats::runif(n, 1, 2), z = stats::runif(n, 0, 10))
  for (k in 1:6) d[[paste0("x", k)]] <- d$x^k
  A0 <- if (seed == 2) 0.05 else 1
  d$y <- sin(3 * d$x) + A0 * exp(-0.5 * d$z) + stats::rnorm(n, 0, 0.01)
  f <- bf(y ~ b0 + b1 * x1 + b2 * x2 + b3 * x3 + b4 * x4 + b5 * x5 +
            b6 * x6 + A * exp(-k * z),
          b0 + b1 + b2 + b3 + b4 + b5 + b6 + A + k ~ 1, nl = TRUE)
  l0 <- stats::lm(y ~ x1 + x2 + x3 + x4 + x5 + x6, data = d)
  t0 <- Sys.time()
  fit <- q(frm(f, data = d, start = list(beta = c(unname(stats::coef(l0)), A0, 0.5))))
  cat(sprintf("frm() %.2f s  ", as.numeric(Sys.time() - t0, units = "secs")))
  show(paste("body seed", seed, "A", A0), fit)
}
dp <- data.frame(x = c(seq(0, 10, length.out = 30), 15 - 1e-3, 15), y = c(rep(0L, 30), 1L, 1L))
show("poisson two counts 1e-3", q(frm(y ~ x, family = poisson(), data = dp)))
cat("CONFIRM QUICK DONE\n")
