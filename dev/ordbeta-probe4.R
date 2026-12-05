# Lane ordbeta, probe 4: the rows of probe 3 section 1 where frmtmb and
# brms 2.24.0 differ on doubles. Output: dev/ordbeta-out/probe4.txt
.libPaths(c("C:/Users/adf44/source/r/wt-ordbeta-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(brms); library(frmtmb)})
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")),
    "brms", format(packageVersion("brms")), "\n")
ob <- frmtmb::ordbeta
set.seed(101)
n <- 2000
y <- c(rep(0, 300), rep(1, 300), runif(n - 600))
for (lkn in c("logit", "probit", "probit_approx", "cloglog", "cauchit")) {
  fam <- ob(lkn)
  eta <- rnorm(n, 0, 3)
  mu <- fam$linkinv(eta)
  phi <- exp(rnorm(n, 1.5, 0.5))
  xi <- rnorm(n, -1.5, 1)
  kap <- exp(rnorm(n, 1, 0.5))
  dp <- list(mu = mu, phi = phi, xi = xi, kappa = kap)
  ours <- fam$lpdf(y, dp, list())
  ref <- brms::dordbeta(y, mu, phi, xi, kap, log = TRUE)
  fin <- is.finite(ref) & is.finite(ours)
  d <- abs(ours - ref) / pmax(abs(ref), 1e-300)
  d[!fin] <- NA
  o <- order(d, decreasing = TRUE)[1:4]
  cat("\n", lkn, "\n")
  print(data.frame(y = y[o], eta = eta[o], mu = mu[o], one_m_mu = 1 - mu[o],
                   xi = xi[o], kappa = kap[o], ours = ours[o], ref = ref[o],
                   rel = d[o]), digits = 6)
  # the rows where brms is finite and ours is at the -1e300 floor
  fl <- which(is.finite(ref) & ours < -1e299)
  cat(" brms finite, ours at the floor:", length(fl), "\n")
  # the rows where both are finite and moderate, the ordinary case
  ok <- fin & abs(ref) < 1e6 & abs(ours) < 1e6
  cat(" moderate rows:", sum(ok), "max rel diff",
      max(d[ok]), "\n")
}
cat("DONE\n")
