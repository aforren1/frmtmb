args <- commandArgs(TRUE)
arm <- if (length(args)) args[[1]] else "before"
libs <- c(if (arm == "after") "C:/Users/adf44/source/r/wt-runoff-lib",
          "C:/Users/adf44/source/r/rellib-r31",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
cat("arm:", arm, "frmtmb", format(packageVersion("frmtmb")),
    "RTMB", format(packageVersion("RTMB")), "brms",
    format(packageVersion("brms")), "lib:", find.package("frmtmb"), "\n")
options(width = 150)
set.seed(3)
x <- rnorm(200)
d <- data.frame(y = cut(x + rnorm(200), c(-Inf, -0.5, 0.5, Inf),
                        labels = FALSE), x = x)
show <- function(fit) {
  print(fit$cert$level); print(names(fit$cert$reasons))
  print(sqrt(diag(vcov(fit))))
  print(fixef(fit))
  s <- summary(fit)
  print(s$fixed); print(s$spec_pars)
  print(suppressWarnings(confint(fit)))
  print(fit$cache$sdr$se_lost)
}
cat("== thres(4) cumulative\n")
fit <- withCallingHandlers(frm(y | thres(4) ~ x, data = d,
                               family = cumulative()),
                           warning = function(w) {
                             cat("W:", conditionMessage(w), "\n")
                             invokeRestart("muffleWarning")
                           })
show(fit)
print(summary(fit))
cat("== ordbeta no 1\n")
set.seed(3)
x <- rnorm(200)
y <- stats::plogis(0.3 + 0.5 * x + rnorm(200, 0, 0.8))
y[1:20] <- 0
fit <- withCallingHandlers(frm(y ~ x, data = data.frame(y = y, x = x),
                               family = ordbeta()),
                           warning = function(w) {
                             cat("W:", conditionMessage(w), "\n")
                             invokeRestart("muffleWarning")
                           })
show(fit)
print(summary(fit))
