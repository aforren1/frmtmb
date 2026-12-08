# Reviewer of lane parity4: the new frmtmb.sample xbeta fixture (data
# drawn at phi 6, kappa 0.15): where does the fit land, is it interior?
.libPaths(c("C:/Users/adf44/source/r/wt-parity4-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
set.seed(20261203)
d <- data.frame(x = stats::runif(30, -1, 1))
d$tr <- sample(5:12, 30, TRUE)
mx <- stats::plogis(0.2 + 0.6 * d$x)
z <- stats::rbeta(30, mx * 6, (1 - mx) * 6)
d$y <- pmin(pmax(1.3 * z - 0.15, 0), 1)
# the test's own ppo_data(), for comparison of the data
src <- readLines("extensions/frmtmb.sample/tests/testthat/test-pp-output.R")
i <- grep("^ppo_data <- function", src)
cat("test ppo_data():\n", paste(src[i:(i + 12)], collapse = "\n"), "\n")
fit <- frm(bf(y ~ x), family = xbeta(), data = d)
print(summary(fit))
cat("betad:", fit$estimates$betad, "\n")
for (kap in c(0.05, 0.15, 0.3, 0.6)) {
  f2 <- suppressWarnings(frm(bf(y ~ x, kappa = kap), family = xbeta(), data = d))
  cat(sprintf("kappa fixed %.2f: logLik %.6f phi %.3f\n", kap,
              as.numeric(logLik(f2)), exp(f2$estimates$betad[1])))
}
cat("DONE\n")
