# Lane compoisk: the fits 0.87.0 measured, on either build.
# 1. brmsfamily("com_poisson") with shape ~ x against brms 2.24.0
#    (n = 400, seed 20261203, rstan, 4 chains of 2000, seed 20261203; the
#    construction of 0.87.0's dev/compois-fit.R). brms is fitted once and
#    its draws kept in dev/compoisk-out/fit-brms.rds.
# 2. compois() with nu ~ z against glmmTMB (n = 600, seed 11; the
#    construction of 0.87.0's dev/compois-probe11.R).
# 3. Both families on data in RTMB's Laplace region (mode near 150,
#    dispersion 3; n = 400, seed 88), where the constant changed: frmtmb
#    against brms's log-likelihood at frmtmb's estimates and against
#    glmmTMB's fit.
#   COMPOISK_ARM=before|after Rscript dev/compoisk-fit.R > dev/compoisk-out/fit-<arm>.txt
source("C:/Users/adf44/source/r/frmtmb-wt-compoisk/dev/compoisk-libs.R")
compoisk_header()
cat("glmmTMB", format(packageVersion("glmmTMB")), "\n")
suppressPackageStartupMessages({library(brms); library(frmtmb)})
out <- file.path(compoisk_wt, "dev/compoisk-out")

rcmp <- function(mu, shape) {
  vapply(seq_along(mu), function(i) {
    y <- 0:(ceiling(mu[i] + 60 * sqrt(mu[i] / min(shape[i], 1))) + 60)
    lw <- shape[i] * (y * log(mu[i]) - lgamma(y + 1))
    sample(y, 1, prob = exp(lw - max(lw)))
  }, 0)
}

cat("\n## 1. com_poisson against brms 2.24.0\n")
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
t0 <- proc.time()[["elapsed"]]
ffit <- frm(frmtmb::bf(y ~ x, shape ~ x),
            family = frmtmb::brmsfamily("com_poisson"), data = dd)
cat(sprintf("frmtmb fit %.2f s\n", proc.time()[["elapsed"]] - t0))
fe <- fixef(ffit)
bd <- as.matrix(bfit, variable = c("b_Intercept", "b_x", "b_shape_Intercept",
                                   "b_shape_x"))
bm <- colMeans(bd); bs <- apply(bd, 2, sd)
fe <- fe[c("Intercept", "x", "shape_Intercept", "shape_x"), ]
fr <- fe[, "Estimate"]; fs <- fe[, "Est.Error"]
print(round(cbind(brms_mean = bm, brms_sd = bs, frmtmb = fr,
                  z = (fr - bm) / bs, se_ratio = fs / bs), 4))
cat(sprintf("logLik %.10f\n", as.numeric(logLik(ffit))))
mu_f <- exp(fr[1] + fr[2] * dd$x)
sh_f <- exp(fr[3] + fr[4] * dd$x)
ll_b <- sum(brms:::dcom_poisson(dd$y, mu_f, sh_f, log = TRUE))
cat(sprintf("brms's log-likelihood at frmtmb's estimates %.10f, frmtmb - brms %.3e\n",
            ll_b, as.numeric(logLik(ffit)) - ll_b))

cat("\n## 2. compois against glmmTMB\n")
set.seed(11)
n <- 600
x <- rnorm(n); z <- rnorm(n)
mu <- exp(1 + 0.4 * x)
nu <- exp(0.5 - 0.6 * z)
y <- vapply(seq_len(n), function(i) {
  k <- 0:400
  sample(k, 1, prob = exp(RTMB::dcompois2(k, mu[i], nu[i], log = TRUE)))
}, 0)
d <- data.frame(x, z, y)
g <- glmmTMB::glmmTMB(y ~ x, dispformula = ~ z,
                      family = glmmTMB::compois(), data = d)
t0 <- proc.time()[["elapsed"]]
f <- frm(bf(y ~ x, nu ~ z), family = compois(), data = d)
cat(sprintf("frmtmb fit %.2f s\n", proc.time()[["elapsed"]] - t0))
gc <- c(glmmTMB::fixef(g)$cond, -glmmTMB::fixef(g)$disp)
gs <- sqrt(c(diag(vcov(g)$cond), diag(vcov(g)$disp)))
fe <- fixef(f)[c("Intercept", "x", "nu_Intercept", "nu_z"), ]
print(cbind(glmmTMB = gc, frmtmb = fe[, "Estimate"],
            z = (fe[, "Estimate"] - gc) / gs,
            se_ratio = fe[, "Est.Error"] / gs))
cat(sprintf("logLik: glmmTMB %.8f frmtmb %.8f, difference %.2e\n",
            as.numeric(logLik(g)), as.numeric(logLik(f)),
            as.numeric(logLik(f)) - as.numeric(logLik(g))))

cat("\n## 3. data in RTMB's Laplace region (mode near 150, dispersion 3)\n")
set.seed(88)
n <- 400
x <- rnorm(n)
mu <- exp(log(150) + 0.1 * x)
y <- rcmp(mu, rep(3, n))
d3 <- data.frame(x, y)
f3 <- frm(frmtmb::bf(y ~ x), family = frmtmb::brmsfamily("com_poisson"),
          data = d3)
fe3 <- fixef(f3)
print(fe3)
ms <- exp(fe3["Intercept", 1] + fe3["x", 1] * x)
ll_b <- sum(brms:::dcom_poisson(y, ms, exp(fe3["shape_Intercept", 1]),
                                log = TRUE))
cat(sprintf("com_poisson logLik %.10f; brms at these estimates %.10f; frmtmb - brms %.3e\n",
            as.numeric(logLik(f3)), ll_b, as.numeric(logLik(f3)) - ll_b))
f4 <- frm(bf(y ~ x), family = compois(), data = d3)
g4 <- glmmTMB::glmmTMB(y ~ x, family = glmmTMB::compois(), data = d3)
gc <- c(glmmTMB::fixef(g4)$cond, -glmmTMB::fixef(g4)$disp)
gs <- sqrt(c(diag(vcov(g4)$cond), diag(vcov(g4)$disp)))
fe4 <- fixef(f4)[c("Intercept", "x", "nu_Intercept"), ]
print(cbind(glmmTMB = gc, frmtmb = fe4[, "Estimate"],
            z = (fe4[, "Estimate"] - gc) / gs,
            se_ratio = fe4[, "Est.Error"] / gs))
cat(sprintf("compois logLik: glmmTMB %.10f frmtmb %.10f, difference %.3e\n",
            as.numeric(logLik(g4)), as.numeric(logLik(f4)),
            as.numeric(logLik(f4)) - as.numeric(logLik(g4))))
cat("\nDONE fit\n")
