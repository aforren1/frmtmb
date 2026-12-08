# Where does the cost of log_dbeta_ad() go? Beta() with (1 | g), n rows,
# seed 20261205, one process, the density swapped in the namespace
# between arms:
#   rtmb     RTMB::dbeta(), the old density
#   lean     log_dbeta_ad() as shipped
#   noseries bd0 by the direct form alone (no series, no blend)
#   lgm      Binet's remainder from lgamma() alone (no series, no blend)
#   bare     the deviance form with both simplifications
# Per arm: the tape's size (operations, from the tape's print), the time
# of one objective and one gradient of the Laplace objective at the start
# (minimum of 5), and a whole fit's time with nlminb's iteration and
# evaluation counts and the logLik.
#   Rscript dev/parity4-prof.R <n> [arms...]
args <- commandArgs(TRUE)
n <- as.integer(args[1])
arms_run <- if (length(args) > 1) args[-1] else
  c("rtmb", "lean", "noseries", "lgm", "bare")
.libPaths(c("C:/Users/adf44/source/r/wt-parity4-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages({library(RTMB); library(frmtmb)})
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
ad_max <- ns$ad_max; ad_min_far <- ns$ad_min_far; ad_smooth01 <- ns$ad_smooth01
lean <- ns$log_dbeta_ad
bd0_direct <- function(x, m) {
  mh <- ad_max(m, 1e-300)
  x * (log(x / mh) + log(mh / m)) + m - x
}
m_lgamma <- function(x) {
  x <- ad_max(x, 2^-1074)
  lgamma(x) - (x - 0.5) * log(x) + x - 0.5 * log(2 * pi)
}
dev_with <- function(bd0, mfun) {
  function(z, zc, p, q, phi) {
    tiny <- 2^-1074
    a <- p * phi
    b <- q * phi
    pc <- ad_max(p, tiny)
    qc <- ad_max(q, tiny)
    zero <- log((a / ad_max(a, tiny)) * (b / ad_max(b, tiny)))
    -phi * (bd0(pc, z) + bd0(qc, zc)) - log(z) - log(zc) +
      0.5 * (log(pc) + log(qc) + log(phi) - log(2 * pi)) -
      mfun(a) - mfun(b) + mfun(phi) + zero
  }
}
arms <- list(
  rtmb = function(z, zc, p, q, phi) RTMB::dbeta(z, p * phi, q * phi, log = TRUE),
  lean = lean,
  noseries = dev_with(bd0_direct, ns$lgamma_binet_any),
  lgm = dev_with(ns$bd0_ad, m_lgamma),
  bare = dev_with(bd0_direct, m_lgamma))[arms_run]
swap <- function(f) {
  unlockBinding("log_dbeta_ad", ns)
  assign("log_dbeta_ad", f, envir = ns)
  lockBinding("log_dbeta_ad", ns)
}
set.seed(20261205)
x <- stats::rnorm(n)
g <- factor(sample(20, n, TRUE))
mu <- stats::plogis(0.3 + 0.5 * x + stats::rnorm(20, 0, 0.3)[g])
d <- data.frame(y = stats::rbeta(n, mu * 50, (1 - mu) * 50), x = x, g = g)
# how long the density's dpars are, and what one row's tape holds
fam <- Beta()
tm <- function(expr, k = 5) {
  e <- substitute(expr)
  min(vapply(seq_len(k), function(i) {
    t0 <- proc.time()[["elapsed"]]
    eval(e, parent.frame(3))
    proc.time()[["elapsed"]] - t0
  }, 0))
}
ops <- function(f) {
  # operations of a 1-row tape of the density, shapes and z on the tape
  F <- RTMB::MakeTape(function(t) f(t[1], 1 - t[1], t[2], 1 - t[2], t[3]),
                      c(0.3, 0.4, 50))
  out <- tryCatch(length(utils::capture.output(F$print())),
                  error = function(e) NA_integer_)
  out
}
res <- NULL
for (r in 1:2) for (k in names(arms)) {
  swap(arms[[k]])
  ob <- frm(bf(y ~ x + (1 | g)), family = Beta(), data = d,
            dry_run = "objective")$obj
  p0 <- ob$par
  t_fn <- tm(ob$fn(p0))
  t_gr <- tm(ob$gr(p0))
  t0 <- proc.time()[["elapsed"]]
  fit <- frm(bf(y ~ x + (1 | g)), family = Beta(), data = d)
  t_fit <- proc.time()[["elapsed"]] - t0
  res <- rbind(res, data.frame(round = r, arm = k, ops_1row = ops(arms[[k]]),
    fn_ms = 1e3 * t_fn, gr_ms = 1e3 * t_gr, fit_s = t_fit,
    iters = fit$opt$iterations,
    fevals = fit$opt$evaluations[["function"]],
    gevals = fit$opt$evaluations[["gradient"]],
    ll = as.numeric(logLik(fit))))
}
swap(lean)
cat("n =", n, "\n")
print(res, digits = 10, row.names = FALSE)
agg <- aggregate(cbind(fn_ms, gr_ms, fit_s) ~ arm, res, min)
agg$fn_ratio <- agg$fn_ms / agg$fn_ms[agg$arm == "rtmb"]
agg$gr_ratio <- agg$gr_ms / agg$gr_ms[agg$arm == "rtmb"]
agg$fit_ratio <- agg$fit_s / agg$fit_s[agg$arm == "rtmb"]
print(agg, digits = 4, row.names = FALSE)
cat("DONE\n")
