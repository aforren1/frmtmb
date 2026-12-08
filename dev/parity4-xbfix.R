# The frmtmb.sample test-pp-output.R xbeta fixture drawn from xbeta: does
# frm() fit it without a warning, over 20 ulp perturbations of y, and
# where does it land? Seeds as the test's ppo_data() (20261203).
args <- commandArgs(TRUE)
lib <- if (length(args) && args[1] != "base") args[1] else NULL
.libPaths(c(lib, "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
set.seed(20261203)
d <- data.frame(x = stats::runif(30, -1, 1))
d$tr <- sample(5:12, 30, TRUE)
mx <- stats::plogis(0.2 + 0.6 * d$x)
z <- stats::rbeta(30, mx * 6, (1 - mx) * 6)
d$y <- pmin(pmax(1.3 * z - 0.15, 0), 1)
cat("rows at 0:", sum(d$y == 0), " at 1:", sum(d$y == 1), "\n")
res <- NULL
for (k in 0:20) {
  dk <- d
  inner <- dk$y > 0 & dk$y < 1
  dk$y[inner] <- dk$y[inner] * (1 + 2e-15 * k)
  w <- character(0)
  fit <- withCallingHandlers(frm(bf(y ~ x), family = xbeta(), data = dk),
                             warning = function(cw) {
                               w <<- c(w, conditionMessage(cw))
                               invokeRestart("muffleWarning")
                             })
  e <- fit$estimates
  res <- rbind(res, data.frame(k = k, nwarn = length(w),
    ll = as.numeric(logLik(fit)), conv = fit$opt$convergence,
    phi = exp(e[["betad"]][1]), w = paste(substr(w, 1, 60), collapse = "|")))
}
print(res, digits = 10)
cat("warned:", sum(res$nwarn > 0), "of", nrow(res), "; ll range",
    diff(range(res$ll)), "\n")
cat("DONE\n")
