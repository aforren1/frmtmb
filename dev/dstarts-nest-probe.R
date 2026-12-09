# Lane dstarts, punch round 1: what a skew_normal fit over (1 | ga/gb)
# names its parameters, so that dev/dstarts-nest.R can read them, and a
# check that an independent skew-normal density (brms's parameterization:
# mu the mean, sigma the sd, alpha the shape) reproduces frmtmb's
# logLik on a fit without random effects.
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
set.seed(1)
n <- 200
d <- data.frame(x = rnorm(n))
d$y <- 0.3 + 0.5 * d$x + RTMBdist::rskewnorm2(n, 0, 1, 4)
f0 <- frm(bf(y ~ x), data = d, family = skew_normal())
print(f0$opt$par)
print(fixef(f0))
dsn <- function(y, mu, sigma, alpha, log = TRUE) {
  delta <- alpha / sqrt(1 + alpha^2)
  omega <- sigma / sqrt(1 - 2 * delta^2 / pi)
  xi <- mu - omega * delta * sqrt(2 / pi)
  z <- (y - xi) / omega
  v <- log(2) - log(omega) + dnorm(z, log = TRUE) +
    pnorm(alpha * z, log.p = TRUE)
  if (log) v else exp(v)
}
p <- f0$opt$par
mu <- p[1] + p[2] * d$x
cat("names:", names(p), "\n")
ll_mine <- sum(dsn(d$y, mu, exp(p[3]), p[4]))
cat(sprintf("logLik frmtmb %.10f  independent %.10f  diff %.3g\n",
            as.numeric(logLik(f0)), ll_mine, as.numeric(logLik(f0)) - ll_mine))
d2 <- data.frame(ga = factor(rep(1:12, each = 8)),
                 gb = factor(rep(c("i", "ii"), length.out = 96)), x = rnorm(96))
d2$y <- d2$x + rnorm(96)
f1 <- suppressWarnings(frm(bf(y ~ x + (1 | ga / gb)), data = d2,
                           family = skew_normal()))
print(f1$opt$par)
print(VarCorr(f1))
print(names(f1$frame$re_blocks))
for (bk in f1$frame$re_blocks) cat(bk$group_name, bk$term_label, "\n")
