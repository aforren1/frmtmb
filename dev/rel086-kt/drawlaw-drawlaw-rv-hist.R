# Review of lane drawlaw, fix round 1: (1) does a call's result depend
# on the calls made on the fit before it, now that the pool grows with
# the largest ndraws asked? On pdc_mix_fit() (reweighted): fit A, seed 5,
# 400 draws; then 6000 draws; then seed 5, 400 draws again. Fit B, built
# the same, seed 5, 400 draws only. (2) pslope:43 of drawlaw-rv-cov.R,
# whose new-level draws stopped the coverage run with NaN: NaN counts.
# (3) the bitwise comparison of the unfired fits is drawlaw-rv-cmp2.R.
# Usage: Rscript drawlaw-rv-hist.R <lib|base>
args <- commandArgs(TRUE)
lib <- args[1]
.libPaths(c(if (lib != "base") lib, "C:/Users/adf44/source/r/rellib-r24",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
q <- function(expr) suppressMessages(suppressWarnings(expr))
mix_fit <- function() {
  set.seed(101)
  x <- stats::rnorm(300)
  invisible(stats::runif(300))
  d <- data.frame(x = x, y = stats::rpois(300, exp(1 + 0.3 * x)))
  q(frm(bf(y ~ x), family = mixture(poisson(), poisson()), data = d))
}
pd <- function(fit, seed, n) {
  set.seed(seed)
  environment(q(ns$predict_par_drawer(fit, TRUE, n)))$D
}
A <- mix_fit()
a1 <- pd(A, 5, 400)
big <- pd(A, 6, 6000)
a2 <- pd(A, 5, 400)
B <- mix_fit()
b1 <- pd(B, 5, 400)
set.seed(5); pa <- q(predict(A, ndraws = 400))
set.seed(5); pb <- q(predict(B, ndraws = 400))
cat(sprintf("history: A first == B %s | A after a 6000-draw call == A first %s (max abs diff %.3g) | predict Estimate A vs B max rel %.3g | pool A %d B %d\n",
            identical(a1, b1), identical(a1, a2), max(abs(a1 - a2)),
            max(abs(pa[, 1] / pb[, 1] - 1)),
            ncol(A$cache[["draw_pool"]]$D %||% matrix(0, 0, 0)),
            ncol(B$cache[["draw_pool"]]$D %||% matrix(0, 0, 0))))
# pslope:43
ilg <- function(x) 1 / (1 + exp(-x))
set.seed(3000 + 43)
G <- 15; m <- 8
d <- data.frame(g = factor(rep(seq_len(G), each = m)),
                x = stats::rnorm(G * m), N = 10L)
u <- stats::rnorm(G, 0, 0.5)
s <- stats::rnorm(G, 0, 0.1)
d$y <- stats::rpois(nrow(d), exp(1 + 0.3 * d$x + u[d$g] + s[d$g] * d$x))
fit <- q(frm(bf(y ~ x + (1 + x | g)), family = poisson(), data = d))
said <- character(0)
set.seed(1)
p <- withCallingHandlers(
  predict(fit, newdata = data.frame(x = 2, g = factor("new"), N = 10L),
          allow_new_levels = TRUE, ndraws = 4000, summary = FALSE)[, 1],
  warning = function(w) {
    said <<- c(said, paste0(class(w)[1], ": ", substr(conditionMessage(w), 1,
                                                       160)))
    invokeRestart("muffleWarning")
  }, message = function(m) {
    said <<- c(said, class(m)[1]); invokeRestart("muffleMessage")
  })
chk <- fit$cache[["draw_check"]]
cat(sprintf("pslope:43 conv %s fire %s wo %s dir %s | NA draws %d of %d | max finite %.4g\n",
            fit$opt$convergence, isTRUE(chk$fire), isTRUE(chk$warn_only),
            format(chk$dir, digits = 4), sum(!is.finite(p)), length(p),
            max(p[is.finite(p)])))
cat(paste("  said:", unique(said)), sep = "\n")
print(round(fit$opt$par, 4))
cat("DONE\n")
