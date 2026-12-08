# Lane compoisk: section 3 of dev/compoisk-fit.R, both families on data
# in RTMB's Laplace region (mode near 150, dispersion 3; n = 400, seed
# 88): frmtmb against brms's log-likelihood at frmtmb's estimates and
# against glmmTMB's fit. The dispersion has its own formula so that
# fixef() holds it.
#   COMPOISK_ARM=before|after Rscript dev/compoisk-fit3.R > dev/compoisk-out/fit3-<arm>.txt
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
cat("\n## 3. data in RTMB's Laplace region (mode near 150, dispersion 3)\n")
set.seed(88)
n <- 400
x <- rnorm(n)
mu <- exp(log(150) + 0.1 * x)
y <- rcmp(mu, rep(3, n))
d3 <- data.frame(x, y)
t0 <- proc.time()[["elapsed"]]
f3 <- frm(frmtmb::bf(y ~ x, shape ~ 1),
          family = frmtmb::brmsfamily("com_poisson"), data = d3)
cat(sprintf("frmtmb fit %.2f s\n", proc.time()[["elapsed"]] - t0))
fe3 <- fixef(f3)
print(fe3)
ms <- exp(fe3["Intercept", 1] + fe3["x", 1] * x)
ll_b <- sum(brms:::dcom_poisson(y, ms, exp(fe3["shape_Intercept", 1]),
                                log = TRUE))
cat(sprintf("com_poisson logLik %.10f; brms at these estimates %.10f; frmtmb - brms %.3e\n",
            as.numeric(logLik(f3)), ll_b, as.numeric(logLik(f3)) - ll_b))
t0 <- proc.time()[["elapsed"]]
f4 <- frm(bf(y ~ x, nu ~ 1), family = compois(), data = d3)
cat(sprintf("frmtmb fit %.2f s\n", proc.time()[["elapsed"]] - t0))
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
cat("\nDONE fit3\n")
