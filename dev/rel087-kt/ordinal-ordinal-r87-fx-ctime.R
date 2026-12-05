# Lane ordinal, fix round 1: the cost of cumulative("cauchit") on the
# tape, 500 x (fn + jac) over 5000 rows, min of 3, and its operations
# per row. Arm "before" is 0.86.0's plain form; the others swap the
# lane's ordinal log odds for one of dev/ordinal-r87-fx-cauchy.R's forms.
# Usage: Rscript dev/ordinal-r87-fx-ctime.R before|lane|A|A2|B ("lane" is the
# installed lane build as it stands)
arm <- commandArgs(TRUE)[1]
.libPaths(c(if (arm != "before") "C:/Users/adf44/source/r/rellib-r26" else "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("KT header frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "brms", format(packageVersion("brms")), find.package("brms"), "\n")
ns <- asNamespace("frmtmb")
forms <- list(
  A = function(x) {
    v <- exp(asinh(x))
    log(atan(v)) - log(atan(1 / v))
  },
  A2 = function(x) {
    v <- exp(asinh(x))
    log(atan(v) / atan(1 / v))
  },
  B = function(x) {
    r <- atan(1 / abs(x))
    sign(x) * (log(pi - r) - log(r))
  })
if (arm %in% names(forms)) {
  L <- ns$frmtmb_links
  L$cauchit$ord_logit_eta <- forms[[arm]]
  unlockBinding("frmtmb_links", ns)
  assign("frmtmb_links", L, envir = ns)
}
set.seed(1)
y <- sample(1:4, 50, TRUE)
x <- rnorm(50)
tau_raw <- c(-1, log(1.5), log(1.5))
fc <- ns$cumulative("cauchit")
mk <- function(x, y) RTMB::MakeTape(function(p) {
  sum(fc$lpdf(y, list(mu = p[1] * x), list(),
              list(tau_raw = c(p[2], tau_raw[-1]))))
}, c(0.5, -1))
o <- trimws(capture.output(print(mk(x, y)$print()))[-1])
nm <- sub(" .*", "", o)
nm <- nm[nzchar(nm) & !nm %in% c("InvOp", "DepOp", "OpName:")]
n <- 5000
x <- rnorm(n)
y <- sample(1:4, n, TRUE)
tc <- mk(x, y)
t <- min(vapply(1:3, function(r) system.time(for (i in 1:500) {
  tc(c(0.5, -1))
  tc$jacobian(c(0.5, -1))
})[["elapsed"]], 0))
cat(sprintf("CTIME %-6s ops/row %.1f  500x(fn+jac) n=5000 %.3f s\n", arm,
            length(nm) / 50, t))
