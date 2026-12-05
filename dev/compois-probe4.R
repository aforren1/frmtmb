# Lane compois: frmtmb's compois() against brms 2.24.0 and a long-series
# reference over the brief's grid (shape 0.3, 1, 3; mu 0.5 to 1000):
# log density, mean, log CDF and log survivor (q = 0, large q, vector
# arguments), draws, and brms's family object and `shape ~ x`.
#
#   COMPOIS_ARM=after Rscript dev/compois-probe4.R > dev/compois-out/probe4-after.txt
#   COMPOIS_ARM=before ... (frmtmb 0.86.0: dpar `nu`, mean parameterization)
source("C:/Users/adf44/source/r/frmtmb-wt-compois/dev/compois-libs.R")
compois_header()
suppressPackageStartupMessages({library(brms); library(frmtmb)})
fam <- frmtmb::compois()
dn <- fam$dpars[2]
cat("dpars:", fam$dpars, "\n")
dp <- function(mu, s) setNames(list(mu, s), c("mu", dn))

ref <- function(mu, nu) {
  K <- ceiling(max(2000, mu + 80 * sqrt(mu / min(nu, 1)) + 1000))
  k <- 0:K
  lw <- nu * (k * log(mu) - lgamma(k + 1))
  m <- max(lw)
  lz <- m + log(sum(exp(lw - m)))
  lp <- lw - lz
  # both tails summed directly in logs, so neither is a complement
  lse <- function(v) { mx <- max(v); mx + log(sum(exp(v - mx))) }
  list(lp = lp, mean = sum(k * exp(lp)),
       lF = function(q) vapply(q, function(x) lse(lp[1:(x + 1)]), 0),
       lS = function(q) vapply(q, function(x) lse(lp[(x + 2):(K + 1)]), 0))
}

grid <- expand.grid(mu = c(0.5, 1, 2, 5, 10, 20, 50, 100, 150, 200, 700,
                           1000), shape = c(0.3, 1, 3))
res <- list()
for (i in seq_len(nrow(grid))) {
  mu <- grid$mu[i]; s <- grid$shape[i]
  r <- ref(mu, s)
  sd0 <- sqrt(mu / s)
  ys <- unique(pmax(0, round(c(0, 1, mu - 3 * sd0, mu, mu + 3 * sd0,
                               mu + 8 * sd0 + 5))))
  lp <- fam$lpdf(ys, dp(mu, s), list())
  lb <- brms:::dcom_poisson(ys, mu, s, log = TRUE)
  m <- fam$post$mean_fn(dp(mu, s), list())
  cd <- frmtmb:::compois_cdf_log(ys, mu, s)
  bF <- brms:::pcom_poisson(ys, mu, s, log.p = TRUE)
  bS <- brms:::pcom_poisson(ys, mu, s, lower.tail = FALSE, log.p = TRUE)
  rF <- r$lF(ys); rS <- r$lS(ys)
  res[[i]] <- data.frame(
    shape = s, mu = mu,
    lpdf_ref = max(abs(lp - r$lp[ys + 1])),
    lpdf_brms = max(abs(lp - lb)),
    mean_rel_ref = m / r$mean - 1,
    mean_rel_brms = m / brms:::mean_com_poisson(mu, s) - 1,
    lF_ref = max(abs(cd$lF - rF) / pmax(1, abs(rF))),
    lS_ref = max(abs(cd$lS - rS) / pmax(1, abs(rS))),
    lF_brms = max(abs(bF - rF) / pmax(1, abs(rF))),
    lS_brms = max(abs(bS - rS) / pmax(1, abs(rS))))
}
tab <- do.call(rbind, res)
cat("\n## max errors per grid point (log scale; CDFs relative where |ref| > 1)\n")
print(format(tab, digits = 3), row.names = FALSE)
cat(sprintf("\nmax |lpdf - ref| %.3e; max |lpdf - brms| %.3e\n",
            max(tab$lpdf_ref), max(tab$lpdf_brms)))
cat(sprintf("max |mean/ref - 1| %.3e; max |mean/brms - 1| %.3e\n",
            max(abs(tab$mean_rel_ref)), max(abs(tab$mean_rel_brms))))
cat(sprintf("max CDF err frmtmb: lF %.3e lS %.3e | brms: lF %.3e lS %.3e\n",
            max(tab$lF_ref), max(tab$lS_ref), max(tab$lF_brms),
            max(tab$lS_brms)))

cat("\n## vector arguments: recycled mu and shape against one call per row\n")
q <- c(0, 3, 7, 40); mu <- c(2, 5); s <- c(0.3, 1, 3, 2)
v <- frmtmb:::compois_cdf_log(q, rep_len(mu, 4), s)
one <- sapply(1:4, function(i)
  unlist(frmtmb:::compois_cdf_log(q[i], rep_len(mu, 4)[i], s[i])))
cat("identical lF:", identical(v$lF, one["lF", ]), " lS:",
    identical(v$lS, one["lS", ]), "\n")
bv <- brms:::pcom_poisson(q, mu, s, log.p = TRUE)
cat("brms pcom_poisson recycled - frmtmb:", format(bv - v$lF, digits = 3),
    "\n")
cat("below the support (q = -1): lF", frmtmb:::compois_cdf_log(-1, 3, 2)$lF,
    " lS", frmtmb:::compois_cdf_log(-1, 3, 2)$lS, "\n")

cat("\n## draws: mean and variance of 2e5 draws against the reference\n")
set.seed(20261203)
for (p in list(c(3, 2), c(3, 0.3), c(20, 3), c(0.5, 0.3))) {
  y <- fam$sim(dp(p[1], p[2]), list(), 2e5)
  r <- ref(p[1], p[2])
  k <- seq_along(r$lp) - 1
  v0 <- sum((k - r$mean)^2 * exp(r$lp))
  cat(sprintf("mu %g shape %g: draw mean %.4f ref %.4f z %.2f | var %.4f ref %.4f\n",
              p[1], p[2], mean(y), r$mean,
              (mean(y) - r$mean) / sqrt(v0 / length(y)), var(y), v0))
}

cat("\n## brms's family object and shape ~ x\n")
f2 <- frmtmb:::as_frmtmb_family(
  brms::brmsfamily("com_poisson", link_shape = "identity"))
print(c(f2$family, unlist(lapply(f2$links, `[[`, "name"))))
set.seed(1)
dd <- data.frame(y = rpois(60, 3), x = rnorm(60))
fit <- tryCatch(frm(frmtmb::bf(y ~ x, shape ~ x),
                    family = brmsfamily("com_poisson"), data = dd),
                error = function(e) e)
print(if (inherits(fit, "error")) conditionMessage(fit) else fixef(fit))
cat("\nDONE probe4\n")
