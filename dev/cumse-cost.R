# Lane cumse, item 4891: the cost of the dense joint-covariance route of a
# whitened REML fit below joint_root_max, and of repeated reads of it. The
# design of dev/sparsese-agree.R (gaussian, degree-7 raw polynomial,
# (1 | g) with `ng` groups of 2 rows), default limit (dense route at 3500
# groups, 3510 joint parameters). Each reader is called twice in a row;
# the second call shows what the memo saves. Prints a digest of every
# result so the two arms can be compared.
#   Rscript dev/cumse-cost.R <base|lane> <groups> <seed> [group sd]
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
ng <- as.integer(a[2])
seed <- as.integer(a[3])
gsd <- if (length(a) >= 4L) as.numeric(a[4]) else 0
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/wt-cumse-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib", dirname(find.package("frmtmb")), "groups", ng, "seed", seed,
    "gsd", gsd, "\n")
q <- function(expr) suppressWarnings(suppressMessages(expr))
set.seed(seed)
n <- 2L * ng
d <- data.frame(x = stats::runif(n, 1, 2),
                g = factor(rep(seq_len(ng), length.out = n)))
d$y <- sin(3 * d$x) + stats::rnorm(ng, 0, gsd)[d$g] + stats::rnorm(n, 0, 0.3)
for (k in 1:7) d[[paste0("x", k)]] <- d$x^k
fo <- y ~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + (1 | g)
t0 <- proc.time()[["elapsed"]]
fit <- q(frm(fo, data = d, REML = TRUE))
invisible(q(frmtmb:::sdr_of(fit)))
cat(sprintf("fit + sdreport %.2f s; joint parameters %d; lost [%s]\n",
            proc.time()[["elapsed"]] - t0,
            nrow(frmtmb:::sdr_of(fit)$jointPrecision),
            paste(frmtmb:::sdr_of(fit)$se_lost, collapse = " ")))
nd <- data.frame(x = seq(1, 2, by = 0.1), g = d$g[1])
for (k in 1:7) nd[[paste0("x", k)]] <- nd$x^k
readers <- list(
  vcov = function() stats::vcov(fit),
  vcov_full = function() stats::vcov(fit, full = TRUE),
  hypothesis = function() {
    hypothesis(fit, c("x1 + x2 = 0", "x7 = 0"))$hypothesis$Est.Error
  },
  fitted_newdata = function() {
    stats::fitted(fit, newdata = nd, re_formula = NA)[, "Est.Error"]
  },
  predict_newdata = function() {
    set.seed(3)
    stats::predict(fit, newdata = nd, re_formula = NA, ndraws = 200)[, 1]
  }
)
for (nm in names(readers)) {
  for (i in 1:2) {
    t <- system.time(v <- q(readers[[nm]]()))[["elapsed"]]
    x <- as.numeric(as.matrix(v))
    cat(sprintf("%-16s call %d  %6.2f s  n %d  sum %.10e  max %.10e\n", nm, i,
                t, length(x), sum(x), max(abs(x))))
  }
}
if (length(a) >= 5L && a[5] == "insample") {
  t <- system.time(v <- q(stats::fitted(fit)[, "Est.Error"]))[["elapsed"]]
  cat(sprintf("%-16s call 1  %6.2f s  n %d  sum %.10e\n", "fitted_insample",
              t, length(v), sum(v)))
}
