# Review of lane compoisk: frmtmb.sample's draws path (tmbstan) on a
# com_poisson and a compois() model with a random intercept, lane core.
.libPaths(c("C:/Users/adf44/source/r/wt-compoisk-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb); library(frmtmb.sample)})
cat("frmtmb", format(packageVersion("frmtmb")), "at",
    dirname(find.package("frmtmb")), "| frmtmb.sample",
    format(packageVersion("frmtmb.sample")), "\n")
draw <- function(mu, nu) vapply(mu, function(v) {
  k <- 0:(ceiling(v + 60 * sqrt((v + 1) / nu)) + 60)
  lw <- nu * (k * log(v) - lgamma(k + 1))
  sample(k, 1, prob = exp(lw - max(lw)))
}, 0)
set.seed(99)
n <- 120
d <- data.frame(x = rnorm(n), g = factor(rep(1:12, 10)))
d$y <- draw(exp(1.5 + 0.3 * d$x + rnorm(12, 0, 0.3)[d$g]), 1.5)
for (fm in list("com_poisson", compois())) {
  lab <- if (is.character(fm)) fm else "compois"
  t0 <- proc.time()[[3]]
  ws <- character()
  r <- tryCatch(withCallingHandlers({
    fit <- frm(bf(y ~ x + (1 | g)), family = fm, data = d)
    s <- frm_sample(fit, chains = 2, iter = 300, cores = 1, seed = 5,
                    refresh = 0)
    ll <- log_lik(s)
    pp <- posterior_predict(s, ndraws = 20)
    sprintf("draws ok: log_lik %d x %d finite %s, sum mean %.4f; pp finite %s",
            nrow(ll), ncol(ll), all(is.finite(ll)), sum(colMeans(ll)),
            all(is.finite(pp)))
  }, warning = function(w) {
    ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning")
  }), error = function(e) paste("ERROR:", conditionMessage(e)))
  cat(sprintf("%s: %s (%.0f s)\n", lab, r, proc.time()[[3]] - t0))
  if (length(ws)) cat("  warnings:", unique(substr(ws, 1, 160)), sep = "\n   ")
}
cat("RV8 DONE\n")
