# Lane compois, fix round 1: compois()'s (mean form) log survivor and
# log CDF against the long series, both builds, at the cases of the
# review (upper tail in the Laplace region, a broad upper tail, lower
# tail of a concentrated distribution), and the cost of compois() draws
# on 2000 distinct pairs at mean 1000.
#   COMPOIS_ARM=before Rscript dev/compois-fix1-surv.R > dev/compois-out/fix1/surv-before.txt
#   COMPOIS_ARM=after  ... > dev/compois-out/fix1/surv-after.txt
source("C:/Users/adf44/source/r/frmtmb-wt-rel087/dev/rel087-kt/compois-compois-libs.R")
compois_header()
suppressPackageStartupMessages(library(frmtmb))
cat("KT header frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "brms", format(packageVersion("brms")), find.package("brms"), "\n")
lse <- function(v) { v <- v[is.finite(v)]; m <- max(v); m + log(sum(exp(v - m))) }
cref <- function(mu, nu, K) {
  y <- 0:K; lg <- nu * lgamma(y + 1)
  mean_at <- function(ll) { lw <- y * ll - lg; sum(y * exp(lw - lse(lw))) }
  ll <- uniroot(function(l) mean_at(l) - mu, nu * log(mu) + c(-40, 40),
                tol = 1e-15)$root
  lw <- y * ll - lg; list(y = y, lp = lw - lse(lw))
}
for (p in list(c(100, 3, 117), c(3000, 0.05, 4225), c(3000, 0.05, 3700),
               c(5, 50, 1), c(150, 10, 110))) {
  r <- cref(p[1], p[2], K = if (p[1] > 1000) 25000L else 4000L)
  got <- frmtmb:::compois_cdf_log(p[3], p[1], p[2])
  rS <- lse(r$lp[r$y > p[3]]); rF <- lse(r$lp[r$y <= p[3]])
  cat(sprintf(paste0("mean %g nu %g q %g: log S err %.3e (ref %.4f), ",
                     "log F err %.3e (ref %.4f)\n"),
              p[1], p[2], p[3], got$lS - rS, rS, got$lF - rF, rF))
}
fam <- compois()
set.seed(2)
m <- 1000 * exp(rnorm(2000, 0, 0.01))
t0 <- proc.time()
y <- fam$sim(list(mu = m, nu = 0.5), list(), 2000)
cat(sprintf("compois draws, 2000 distinct pairs at mean 1000: %.2f s\n",
            (proc.time() - t0)[["elapsed"]]))
t0 <- proc.time()
g <- frmtmb:::com_poisson_probs(1, 1)
invisible(lgamma(seq_len(8388608)))
cat(sprintf("lgamma over 2^23 counts: %.2f s\n",
            (proc.time() - t0)[["elapsed"]]))
