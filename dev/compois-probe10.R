# Lane compois: glmmTMB's compois(), the reference for the mean
# parameterization. Which parameter its dispersion is, its
# log-likelihood against RTMB::dcompois2(), and whether "compois2" is in
# brms's or glmmTMB's family vocabulary.
#   Rscript dev/compois-probe10.R > dev/compois-out/probe10.txt
source("C:/Users/adf44/source/r/frmtmb-wt-compois/dev/compois-libs.R")
compois_header()
cat("glmmTMB", format(packageVersion("glmmTMB")), "\n")
bf <- sub("^[.]family_", "", grep("^[.]family_", ls(asNamespace("brms"), all.names = TRUE), value = TRUE))
cat("brms families with 'pois':", grep("pois", bf, value = TRUE), "\n")
gf <- ls(asNamespace("glmmTMB"))
cat("glmmTMB objects matching compois:", grep("compois", gf, value = TRUE),
    "\n")
cat("'compois2' in brms:", "compois2" %in% bf, "; in glmmTMB:",
    "compois2" %in% gf, "\n")
set.seed(4)
n <- 500
x <- rnorm(n)
mu <- exp(1 + 0.4 * x)
y <- vapply(mu, function(m) {
  k <- 0:300
  sample(k, 1, prob = exp(RTMB::dcompois2(k, m, 2.5, log = TRUE)))
}, 0)
g <- glmmTMB::glmmTMB(y ~ x, family = glmmTMB::compois(),
                      data = data.frame(x, y))
print(summary(g)$coefficients$cond)
cat("sigma(g):", sigma(g), " betadisp:", g$fit$par[names(g$fit$par) ==
                                                   "betadisp"], "\n")
b <- glmmTMB::fixef(g)$cond
m <- exp(b[1] + b[2] * x)
for (nu in c(sigma(g), 1 / sigma(g))) {
  cat(sprintf("nu = %.6f: sum dcompois2 %.8f  logLik(g) %.8f\n", nu,
              sum(RTMB::dcompois2(y, m, nu, log = TRUE)),
              as.numeric(logLik(g))))
}
saveRDS(list(x = x, y = y), file.path(
  "C:/Users/adf44/source/r/frmtmb-wt-compois/dev/compois-out",
  "probe10-data.rds"))
