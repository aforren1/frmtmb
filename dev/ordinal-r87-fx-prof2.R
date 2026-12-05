# Lane ordinal, fix round 1 (review finding 2): the tape per row.
# For each link: the operations RTMB records per row (every kind, atomic
# ones included, counted on a 50-row tape) and the time of
# 50 x (value + jacobian) on a 5000-row tape, min of 2, for
#   - bernoulli's density (the robust branch reads the log odds),
#   - cumulative()'s density, categories 1..4 at random.
# Usage: Rscript dev/ordinal-r87-fx-prof2.R before|after
arm <- commandArgs(TRUE)[1]
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/wt-ordinal-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm:", arm, "lib: frmtmb", find.package("frmtmb"), "\n")
ns <- asNamespace("frmtmb")
nops <- function(tp) {
  o <- capture.output(print(tp$print()))
  o <- trimws(o[-1])
  nm <- sub(" .*", "", o)
  nm <- nm[nzchar(nm) & !nm %in% c("InvOp", "DepOp", "OpName:")]
  tab <- sort(table(nm), decreasing = TRUE)
  k <- min(7, length(tab))
  list(n = length(nm), top = paste(sprintf("%s %.1f", names(tab)[1:k],
                                           as.integer(tab)[1:k] / 50),
                                   collapse = ", "))
}
timeit <- function(tp, p) {
  min(vapply(1:2, function(r) system.time(for (i in 1:50) {
    tp(p)
    tp$jacobian(p)
  })[["elapsed"]], 0))
}
set.seed(1)
tau_raw <- c(-1, log(1.5), log(1.5))
bern <- function(fb, L, x, yb) function(p) {
  e <- p[1] + p[2] * x
  sum(fb$lpdf(yb, list(mu = L$linkinv(e), .eta_mu = e), list()))
}
cumu <- function(fc, x, y) function(p) {
  sum(fc$lpdf(y, list(mu = p[1] * x), list(),
              list(tau_raw = c(p[2], tau_raw[-1]))))
}
for (lk in c("logit", "probit", "cloglog", "cauchit", "softit")) {
  L <- ns$get_link(lk)
  fb <- ns$bernoulli(lk)
  fc <- ns$cumulative(lk)
  for (n in c(50, 5000)) {
    x <- rnorm(n)
    y <- sample(1:4, n, TRUE)
    yb <- rbinom(n, 1, 0.5)
    tb <- RTMB::MakeTape(bern(fb, L, x, yb), c(0.1, 0.5))
    tc <- RTMB::MakeTape(cumu(fc, x, y), c(0.5, -1))
    if (n == 50) {
      ob <- nops(tb)
      oc <- nops(tc)
      cat(sprintf("OPS  %-8s bernoulli  %6.1f/row [%s]\n", lk, ob$n / 50,
                  ob$top))
      cat(sprintf("OPS  %-8s cumulative %6.1f/row [%s]\n", lk, oc$n / 50,
                  oc$top))
    } else {
      cat(sprintf("TIME %-8s bernoulli  n=5000 50x(fn+jac) %.3f s\n", lk,
                  timeit(tb, c(0.1, 0.5))))
      cat(sprintf("TIME %-8s cumulative n=5000 50x(fn+jac) %.3f s\n", lk,
                  timeit(tc, c(0.5, -1))))
    }
  }
}
cat("PROF2 DONE", arm, "\n")
