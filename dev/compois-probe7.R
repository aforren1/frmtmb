# Lane compois: the trunc(lb = 6, ub = 8) row at mu 2, shape 30 of brms
# 2.24.0's tests.com_poisson.R, which frmtmb scored +596.7 (probe6).
#   COMPOIS_ARM=after Rscript dev/compois-probe7.R > dev/compois-out/probe7.txt
source("C:/Users/adf44/source/r/frmtmb-wt-compois/dev/compois-libs.R")
compois_header()
suppressPackageStartupMessages(library(frmtmb))
print(frmtmb:::compois_cdf_log(c(5, 8), 2, 30))
lse <- function(v) { mx <- max(v); mx + log(sum(exp(v - mx))) }
k <- 0:200
lw <- 30 * (k * log(2) - lgamma(k + 1)); lz <- lse(lw)
cat("ref lS(5)", lse(lw[k > 5]) - lz, " lS(8)", lse(lw[k > 8]) - lz, "\n")
fam <- frmtmb::compois()
av <- list(trunc_lb = 6, trunc_ub = 8)
cat("row_lpdf trunc 6..8:",
    frmtmb::row_lpdf(fam, 6, 6, list(mu = 2, shape = 30), av, NULL,
                     exact = TRUE), "\n")
# the same window for poisson far in its upper tail, where both CDFs
# round to one
pf <- stats::poisson()
pf <- frmtmb:::as_frmtmb_family(pf)
cat("poisson trunc 16..18 at mu 2:",
    frmtmb::row_lpdf(pf, 16, 16, list(mu = 2), list(trunc_lb = 16, trunc_ub = 18),
                     NULL, exact = TRUE),
    " ref", dpois(16, 2, log = TRUE) - log(sum(dpois(16:18, 2))), "\n")
lw2 <- function(q) frmtmb:::compois_cdf_log(q, 2, 30)
for (q in c(5, 6, 7, 8, 9, 12, 20)) {
  r <- lw2(q)
  cat(sprintf("q %2d lF %.6e lS %.10f ref lS %.10f\n", q, r$lF, r$lS,
              lse(lw[k > q]) - lz))
}
