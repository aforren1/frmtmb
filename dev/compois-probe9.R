# Lane compois: the recovery case of test-compois.R ("recovers mu and
# shape regressions"), fitted by either build in its own spelling, so
# the base build's failure is behavioral and not the missing dpar name.
#   COMPOIS_ARM=before Rscript dev/compois-probe9.R > dev/compois-out/probe9-before.txt
#   COMPOIS_ARM=after  ... > dev/compois-out/probe9-after.txt
source("C:/Users/adf44/source/r/frmtmb-wt-compois/dev/compois-libs.R")
compois_header()
suppressPackageStartupMessages(library(frmtmb))
set.seed(1938)
n <- 1500
x <- stats::rnorm(n)
mu <- exp(1.5 + 0.3 * x)
s <- exp(0.4 - 0.5 * x)
y <- vapply(seq_len(n), function(i) {
  k <- 0:200
  lw <- s[i] * (k * log(mu[i]) - lgamma(k + 1))
  sample(k, 1, prob = exp(lw - max(lw)))
}, 0)
dn <- compois()$dpars[2]
f <- bf(stats::as.formula("y ~ x"), stats::as.formula(paste(dn, "~ x")))
fit <- frm(f, family = compois(), data = data.frame(x, y))
fe <- fixef(fit)
print(cbind(fe[, 1:2], truth = c(1.5, 0.4, 0.3, -0.5),
            z = (fe[, "Estimate"] - c(1.5, 0.4, 0.3, -0.5)) /
              fe[, "Est.Error"]))
