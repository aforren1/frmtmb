# Lane ppout: why brms 2.24.0's truncated geometric mean differs from
# frmtmb's: brms caps ub at 3 * max(mu) (posterior_epred_trunc_geometric)
.libPaths(c("C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib: brms", as.character(packageVersion("brms")), "\n")
n <- 40
set.seed(20261203)
d <- data.frame(x = runif(n, -1, 1), tr = sample(8:14, n, TRUE))
d$y <- pmin(pmax(rnbinom(n, mu = exp(1 + d$x), size = 1), 1), 15)
fit <- suppressWarnings(frm(bf(y | trunc(lb = 1, ub = 15) ~ x),
                            family = geometric(), data = d))
mu <- as.numeric(eval_dpars(fit)[[1L]]$mu)
cat("max(mu) =", max(mu), " 3 * max(mu) =", 3 * max(mu), "\n")
fm <- as.numeric(fitted(fit)[, "Estimate"])
incl <- function(ub) vapply(mu, function(m) {
  ks <- 1:ub; pk <- dnbinom(ks, mu = m, size = 1); sum(ks * pk) / sum(pk)
}, 0)
cat("frmtmb vs inclusive, ub = 15: maxrel", max(abs(fm - incl(15)) / fm), "\n")
cap <- floor(3 * max(mu))
prep <- structure(list(ndraws = 2L, nobs = n), class = "brmsprep")
prep$dpars <- list(mu = matrix(mu, 2, n, byrow = TRUE))
prep$family <- brms::brmsfamily("geometric")
bm <- suppressMessages(brms:::posterior_epred_trunc_geometric(
  prep, matrix(1, 2, n), matrix(15, 2, n)))[1, ]
cat("brms vs inclusive with ub capped at", cap, ": maxrel",
    max(abs(bm - incl(cap)) / bm), "\n")
cat("brms vs frmtmb: maxrel", max(abs(bm - fm) / fm), "\n")
