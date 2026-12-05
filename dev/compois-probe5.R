# Lane compois: where the log survivor of compois_cdf_log() is off in
# TMB's Laplace region (probe4's lS_ref column).
#   COMPOIS_ARM=after Rscript dev/compois-probe5.R > dev/compois-out/probe5.txt
source("C:/Users/adf44/source/r/frmtmb-wt-compois/dev/compois-libs.R")
compois_header()
suppressPackageStartupMessages(library(frmtmb))
lse <- function(v) { mx <- max(v); mx + log(sum(exp(v - mx))) }
for (p in list(c(100, 3), c(700, 0.3), c(50, 3))) {
  mu <- p[1]; s <- p[2]
  K <- 5000; k <- 0:K
  lw <- s * (k * log(mu) - lgamma(k + 1)); lz <- lse(lw); lp <- lw - lz
  sd0 <- sqrt(mu / s)
  ys <- unique(pmax(0, round(c(0, 1, mu - 3 * sd0, mu, mu + 3 * sd0,
                               mu + 8 * sd0 + 5))))
  cd <- frmtmb:::compois_cdf_log(ys, mu, s)
  rF <- sapply(ys, function(x) lse(lp[1:(x + 1)]))
  rS <- sapply(ys, function(x) lse(lp[(x + 2):(K + 1)]))
  print(data.frame(mu = mu, shape = s, q = ys, lF = cd$lF, rF = rF,
                   dF = cd$lF - rF, lS = cd$lS, rS = rS, dS = cd$lS - rS))
}
