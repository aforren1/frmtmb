# The 0.87.0 consolidation's check of a backlog MEDIUM: a truncated
# com_poisson fit to 40 counts clamped into [1, 8] (ms3-chain.R's data)
# ends at mu 1.9e-318, shape 6.5e-5 with convergence code 0.
# (a) the conditions frm() and summary() give; (b) whether that is the
# supremum of the truncated likelihood: along shape -> 0 with
# shape * log(mu) = c held, the mode-form mass tends to exp(c y) on the
# window, a truncated geometric; its maximum over c is computed directly,
# with brms 2.24.0's dcom_poisson() at the fit's parameters, and the
# profile of the fit's own likelihood along the path; (c) compois() (the
# mean form, the family this name gave through 0.86.0) on the same data.
#   Rscript dev/rel087-kt/cpclamp.R <lib> <arm label>
a <- commandArgs(trailingOnly = TRUE)
.libPaths(c(a[1], "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("ARM", a[2], "| frmtmb", format(packageVersion("frmtmb")),
    find.package("frmtmb"), "| brms", format(packageVersion("brms")),
    find.package("brms"), "\n")
rcp <- getFromNamespace("rcom_poisson", "brms")
set.seed(20261204)
invisible(rcp(40L, 3, 2))
y <- pmin(pmax(rcp(40L, 3, 0.3), 1), 8)
d <- data.frame(y = y)
cat("y:", y, "\n")
conds <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr, warning = function(c) {
    w <<- c(w, paste0("[", class(c)[1], "] ", conditionMessage(c)))
    invokeRestart("muffleWarning")
  }, message = function(c) {
    w <<- c(w, paste0("[message] ", trimws(conditionMessage(c))))
    invokeRestart("muffleMessage")
  })
  list(value = v, conds = w)
}
show_fit <- function(lab, fam) {
  r <- conds(frm(bf(y | trunc(lb = 1, ub = 8) ~ 1), family = fam, data = d))
  fit <- r$value
  cat("\n==", lab, "\nconditions at frm():", length(r$conds), "\n")
  if (length(r$conds)) cat(paste0("  ", substr(r$conds, 1, 300)), sep = "\n")
  cat("convergence code:", fit$opt$convergence, " message:",
      fit$opt$message, "\n")
  cat("logLik:", format(as.numeric(logLik(fit)), digits = 15), "\n")
  dp <- eval_dpars(fit)[[1L]]
  print(lapply(dp, function(v) unique(signif(v, 8))))
  s <- conds(summary(fit))
  cat("conditions at summary():", length(s$conds), "\n")
  if (length(s$conds)) cat(paste0("  ", substr(s$conds, 1, 300)), sep = "\n")
  print(s$value$fixed %||% s$value)
  invisible(list(fit = fit, dp = dp))
}
out <- list()
if (identical(a[2], "r26")) {
  out$cp <- show_fit("com_poisson (brms 2.24.0's mode form)",
                     brmsfamily("com_poisson"))
}
out$co <- show_fit("compois() (mean form)", compois())

# the limit: shape -> 0 with shape * log(mu) = cc gives mass exp(cc y)
# on 1..8 (the shape * lgamma(y + 1) term vanishes)
k <- 1:8
lse <- function(x) { m <- max(x); m + log(sum(exp(x - m))) }
lim <- function(cc) sum(cc * y) - length(y) * lse(cc * k)
o <- optimize(lim, c(-5, 5), maximum = TRUE, tol = 1e-12)
cat("\nlimit family exp(c y) on 1..8: max logLik", format(o$objective,
    digits = 15), "at c", format(o$maximum, digits = 10), "\n")
cat("uniform on 1..8:", format(-length(y) * log(8), digits = 15), "\n")

# brms 2.24.0's mass at the fit's parameters, renormalized over 1..8
if (!is.null(out$cp)) {
  mu <- unique(out$cp$dp$mu)[1]; sh <- unique(out$cp$dp$shape)[1]
  lp <- brms:::dcom_poisson(k, mu = mu, shape = sh, log = TRUE)
  cat("brms dcom_poisson at the fit: logLik", format(sum(lp[y]) -
      length(y) * lse(lp), digits = 15), " c = shape*log(mu) =",
      format(sh * log(mu), digits = 10), "\n")
  # the direct mode-form likelihood along the path: for shape from 1e-1
  # to 1e-7, the best mu (profile) and its logLik
  ll <- function(lmu, sh) {
    lq <- sh * (k * lmu - lgamma(k + 1))
    sum(lq[y]) - length(y) * lse(lq)
  }
  for (sh in 10^-(1:7)) {
    p <- optimize(function(lmu) ll(lmu, sh), c(-1e9, 50), maximum = TRUE,
                  tol = 1e-10)
    cat(sprintf("profile shape %.0e: best log(mu) %.6g, logLik %.12f\n",
                sh, p$maximum, p$objective))
  }
}
cat("CPCLAMP DONE\n")
