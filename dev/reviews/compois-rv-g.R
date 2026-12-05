# Reviewer probe G (lane compois): do the two forms share a maximum when mu
# has an intercept alone but the dispersion has a predictor? And nl fits.
.libPaths(c("C:/Users/adf44/source/r/wt-compois-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "\n")
set.seed(1)
n <- 400
z <- rnorm(n); x <- rnorm(n)
sh <- exp(0.5 - 0.8 * z)
y <- vapply(seq_len(n), function(i) { k <- 0:300; lw <- sh[i] * (k * log(4) - lgamma(k + 1)); sample(k, 1, prob = exp(lw - max(lw))) }, 0)
d <- data.frame(y, z, x)
a <- frm(bf(y ~ 1, nu ~ z), family = compois(), data = d)
b <- frm(bf(y ~ 1, shape ~ z), family = brmsfamily("com_poisson"), data = d)
cat(sprintf("mu ~ 1, dispersion ~ z: logLik compois %.6f com_poisson %.6f diff %.4f\n",
            logLik(a), logLik(b), as.numeric(logLik(a)) - as.numeric(logLik(b))))
nl1 <- tryCatch(frm(bf(y ~ exp(a0 + a1 * x), a0 + a1 ~ 1, nl = TRUE), family = compois(), data = d),
                error = function(e) conditionMessage(e))
nl2 <- tryCatch(frm(bf(y ~ exp(a0 + a1 * x), a0 + a1 ~ 1, nl = TRUE), family = brmsfamily("com_poisson"), data = d),
                error = function(e) conditionMessage(e))
l1 <- frm(y ~ x, family = compois(), data = d); l2 <- frm(y ~ x, family = "com_poisson", data = d)
f <- function(m) if (is.character(m)) m else sprintf("%s ll %.8f", family(m)$family, as.numeric(logLik(m)))
cat("nl compois:", f(nl1), " linear:", f(l1), "\n")
cat("nl com_poisson:", f(nl2), " linear:", f(l2), "\n")
