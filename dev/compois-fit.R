# Lane compois, item 3: a com_poisson fit with `shape ~ x` in brms 2.24.0
# (rstan, 4 chains of 2000, seed 20261203) against frmtmb's maximum
# likelihood fit on the same data, as the difference over brms's
# posterior sd; and frmtmb's fitted() mean against brms's posterior_epred()
# at brms's posterior mean coefficients.
#
#   COMPOIS_ARM=after Rscript dev/compois-fit.R > dev/compois-out/fit-after.txt
#   COMPOIS_ARM=before ... (frmtmb 0.86.0 fits `nu ~ x` in its mean
#   parameterization; brms is not refitted, its draws are read from disk)
source("C:/Users/adf44/source/r/frmtmb-wt-compois/dev/compois-libs.R")
compois_header()
suppressPackageStartupMessages({library(brms); library(frmtmb)})
out <- "C:/Users/adf44/source/r/frmtmb-wt-compois/dev/compois-out"

# draws from the mode parameterization by its own weights, independent
# of both packages
rcmp <- function(mu, shape) {
  vapply(seq_along(mu), function(i) {
    y <- 0:(ceiling(mu[i] + 60 * sqrt(mu[i] / min(shape[i], 1))) + 60)
    lw <- shape[i] * (y * log(mu[i]) - lgamma(y + 1))
    sample(y, 1, prob = exp(lw - max(lw)))
  }, 0)
}
set.seed(20261203)
n <- 400
dd <- data.frame(x = rnorm(n))
dd$y <- rcmp(exp(1.5 + 0.3 * dd$x), exp(0.4 - 0.5 * dd$x))
cat(sprintf("n %d, mean y %.3f, var y %.3f\n", n, mean(dd$y), var(dd$y)))

bfile <- file.path(out, "fit-brms.rds")
if (!file.exists(bfile)) {
  t0 <- proc.time()
  bfit <- brm(brms::bf(y ~ x, shape ~ x), data = dd,
              family = brms::brmsfamily("com_poisson"), chains = 4,
              iter = 2000, seed = 20261203, refresh = 0, backend = "rstan")
  cat(sprintf("brms fit in %.0f s\n", (proc.time() - t0)[["elapsed"]]))
  saveRDS(bfit, bfile)
}
bfit <- readRDS(bfile)
print(summary(bfit)$fixed[, c("Estimate", "Est.Error", "Rhat", "Bulk_ESS")])

f <- if ("shape" %in% frmtmb::compois()$dpars) {
  frmtmb::bf(y ~ x, shape ~ x)
} else {
  frmtmb::bf(y ~ x, nu ~ x)
}
ffit <- frm(f, family = frmtmb::brmsfamily("com_poisson"), data = dd)
fe <- fixef(ffit)
print(fe)
bd <- as.matrix(bfit, variable = c("b_Intercept", "b_x", "b_shape_Intercept",
                                   "b_shape_x"))
bm <- colMeans(bd); bs <- apply(bd, 2, sd)
# frmtmb orders the dispersion's intercept second, brms's last but one;
# its rows are matched by name (frmtmb's nu_ is brms's shape_ on 0.86.0)
key <- sub("^nu_", "shape_", rownames(fe))
fe <- fe[match(c("Intercept", "x", "shape_Intercept", "shape_x"), key), ]
fr <- fe[, "Estimate"]; fs <- fe[, "Est.Error"]
cat("\n(frmtmb - brms posterior mean) / posterior sd, and SE / posterior sd:\n")
print(round(cbind(brms_mean = bm, brms_sd = bs, frmtmb = fr,
                  z = (fr - bm) / bs, se_ratio = fs / bs), 4))

cat("\nfitted mean at brms's posterior mean coefficients:\n")
nd <- data.frame(x = c(-1.5, 0, 1.5))
mu_b <- exp(bm[1] + bm[2] * nd$x)
sh_b <- exp(bm[3] + bm[4] * nd$x)
m_brms <- brms:::mean_com_poisson(mu_b, sh_b)
m_frm <- frmtmb::compois()$post$mean_fn(
  setNames(list(mu_b, sh_b), c("mu", frmtmb::compois()$dpars[2])), list())
print(cbind(x = nd$x, brms = m_brms, frmtmb = m_frm, rel = m_frm / m_brms - 1))
ep <- colMeans(posterior_epred(bfit, newdata = nd))
fm <- fitted(ffit, newdata = nd)
print(cbind(x = nd$x, brms_epred_mean = ep, frmtmb_fitted = fm[, 1]))
cat("\nDONE fit\n")
