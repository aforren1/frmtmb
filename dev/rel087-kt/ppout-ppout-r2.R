# Lane ppout, item 3 (brms#1815): bayes_R2() of frmtmb draws against
# brms 2.24.0's own estimator functions applied to the same draws
# (.bayes_R2(), .var_res_gaussian(), .var_res_bernoulli(), and the
# residual form of bayes_R2_residual()).
# Usage: Rscript dev/ppout-r2.R <arm>   (after | before). Seed 20261203
# for the data, 7 for the chains.
a <- commandArgs(trailingOnly = TRUE)
arm <- if (length(a)) a[1] else "after"
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/rellib-r26" else "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({
  library(frmtmb)
  library(frmtmb.sample)
})
cat("lib: frmtmb.sample", as.character(packageVersion("frmtmb.sample")),
    dirname(find.package("frmtmb.sample")), "| brms",
    as.character(packageVersion("brms")), "\n")
cat("KT header frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "brms", format(packageVersion("brms")), find.package("brms"), "\n")
b <- asNamespace("brms")
set.seed(20261203)
n <- 80
d <- data.frame(x = rnorm(n))
d$yg <- rnorm(n, 1 + d$x, exp(-0.3 + 0.4 * d$x))
d$yb <- rbinom(n, 1, plogis(0.3 + d$x))
d$yp <- rpois(n, exp(0.5 + 0.5 * d$x))
samp <- function(form, fam) {
  fit <- suppressWarnings(frm(form, family = fam, data = d))
  suppressWarnings(suppressMessages(
    frm_sample(fit, chains = 1, iter = 300, refresh = 0, seed = 7)))
}
rep_one <- function(label, ds, ref) {
  r2 <- tryCatch(withCallingHandlers(bayes_R2(ds, summary = FALSE),
    warning = function(w) {
      cat("  WARNING:", gsub("\n", "\\\\n", conditionMessage(w)), "\n")
      invokeRestart("muffleWarning")
    }), error = function(e) {
      cat("  ERROR:", conditionMessage(e), "\n"); NULL
    })
  if (is.null(r2)) return(invisible())
  cat(sprintf("R2 %-28s frmtmb-vs-brms maxrel=%.3e  frmtmb mean %.6f  brms mean %.6f\n",
              label, max(abs(r2[, 1] - ref) / ref), mean(r2[, 1]),
              mean(ref)))
}

# gaussian with sigma ~ x: the model form averages sigma over the rows
ds <- samp(bf(yg ~ x, sigma ~ x), gaussian())
ep <- posterior_epred(ds)
vr <- b$.var_res_gaussian(ep, args_ypred = list(ds))
rep_one("gaussian, sigma ~ x", ds, as.numeric(b$.bayes_R2(ep, vr)))
res <- matrixStats::rowVars(-1 * sweep(ep, 2, d$yg))
cat(sprintf("   gaussian model vs residual reference: maxrel=%.3e\n",
            max(abs(b$.bayes_R2(ep, vr) - b$.bayes_R2(ep, res)) /
                  b$.bayes_R2(ep, res))))
# bernoulli: Tjur's pseudo-variance
ds <- samp(bf(yb ~ x), bernoulli())
ep <- posterior_epred(ds)
rep_one("bernoulli", ds,
        as.numeric(b$.bayes_R2(ep, b$.var_res_bernoulli(ep))))
# poisson: brms falls back to the residual form, with its warning
ds <- samp(bf(yp ~ x), poisson())
ep <- posterior_epred(ds)
res <- matrixStats::rowVars(-1 * sweep(ep, 2, d$yp))
rep_one("poisson (residual fallback)", ds,
        as.numeric(b$.bayes_R2(ep, res)))
if (arm == "after") {
  r <- tryCatch(bayes_R2(ds, method = "model"), error = function(e) e)
  cat("poisson method = 'model':", conditionMessage(r), "\n")
  r <- bayes_R2(ds, method = "residual", summary = FALSE)
  cat(sprintf("poisson method = 'residual' (no warning) maxrel=%.3e\n",
              max(abs(r[, 1] - b$.bayes_R2(ep, res)) / b$.bayes_R2(ep, res))))
}
