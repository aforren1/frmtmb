# Lane ordinal, round of 2026-12-03: the three-component mixture of
# test-nonfinite-gradient.R on the base and the lane build: where it
# ends, and what it says. Usage: Rscript <this> before|after
arm <- commandArgs(TRUE)[1]
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/wt-ordinal-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib: frmtmb", find.package("frmtmb"), "\n")
set.seed(20261005 + 31)
n <- 400
x <- rnorm(n)
rnorm(n)
sample(c("a", "b"), n, TRUE)
rbinom(n, 1, 0.4)
rlogis(n)
runif(n)
runif(n, 0.5, 2)
cls3 <- sample(1:3, n, TRUE, prob = c(0.3, 0.3, 0.4))
lat <- c(1.5, -0.8, 0.3)[cls3] * x + c(1.5, -1.5, 0)[cls3] + rlogis(n)
d <- data.frame(y = as.integer(cut(lat, c(-Inf, -1.5, 0, 1.5, Inf))), x = x)
said <- character(0)
fit <- withCallingHandlers(
  frm(bf(y ~ x), family = mixture(cumulative("probit"), sratio("cloglog"),
                                  acat()), data = d),
  message = function(m) {
    said <<- c(said, paste("MESSAGE:", conditionMessage(m)))
    invokeRestart("muffleMessage")
  },
  warning = function(w) {
    said <<- c(said, paste("WARNING:", conditionMessage(w)))
    invokeRestart("muffleWarning")
  })
cat(sprintf("MIX3 %s logLik=%.10f conv=%d max|grad|=%.3g\n", arm,
            as.numeric(logLik(fit)), fit$opt$convergence,
            max(abs(fit$obj$gr(fit$opt$par)))))
cat(substr(said, 1, 200), sep = "\n")
