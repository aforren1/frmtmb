# Second arm: factr = 1, pgtol = 0. Locate the D1/D2 disagreement of test-pooled-anova.R between frmtmb
# and mice. Usage: Rscript misc-mice-probe.R <arm> <out>
# arm "320": uplib-r87 (mice 3.20.0) ahead of the base build;
# arm "319": the base build and the user library (mice 3.19.0).
# LIB (optional third arg) puts a frmtmb build ahead of both.
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
out <- a[2]
lib <- if (length(a) > 2) a[3] else NULL
.libPaths(c(lib, if (arm == "320") "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
sink(out)
cat("mice", as.character(packageVersion("mice")), "mitml",
    as.character(packageVersion("mitml")), "frmtmb",
    as.character(packageVersion("frmtmb")), dirname(find.package("frmtmb")),
    "\n")
rel <- function(a, b) max(abs(unname(a) / unname(b) - 1))
# the test's construction, verbatim
set.seed(9)
n <- 200
dp <- data.frame(x = rnorm(n), z = rnorm(n))
dp$y <- rpois(n, exp(0.3 + 0.4 * dp$x + 0.2 * dp$z))
dp$x[runif(n) < 0.2] <- NA
imp <- mice::mice(dp, m = 8, seed = 3, printFlag = FALSE)
cmp <- mice::complete(imp, "all")
cat("imputed x checksum:", sum(sapply(cmp, function(d) sum(d$x))), "\n")
saveRDS(cmp, sub("[.]txt$", "-cmp.rds", out))
ctl <- frmtmb_control(optimizer = "optim", optCtrl = list(factr = 1, pgtol = 0, maxit = 1000))
ctl_old <- frmtmb_control(optimizer = "optim",
                      optCtrl = list(method = "BFGS", maxit = 1000,
                                     reltol = 1e-14))
m1 <- withCallingHandlers(frm_multiple(bf(y ~ x + z) + poisson(), data = cmp, control = ctl), warning = function(w) {cat("WARN:", conditionMessage(w), "
"); invokeRestart("muffleWarning")})
m0 <- withCallingHandlers(frm_multiple(bf(y ~ x) + poisson(), data = cmp, control = ctl), warning = function(w) {cat("WARN:", conditionMessage(w), "
"); invokeRestart("muffleWarning")})
g1 <- with(imp, glm(y ~ x + z, family = poisson, control =
                      glm.control(epsilon = 1e-14, maxit = 100)))
g0 <- with(imp, glm(y ~ x, family = poisson, control =
                      glm.control(epsilon = 1e-14, maxit = 100)))
g1d <- with(imp, glm(y ~ x + z, family = poisson))
g0d <- with(imp, glm(y ~ x, family = poisson))

cat("\n## per-imputation agreement, frmtmb (BFGS) vs glm (tight IRLS)\n")
for (j in seq_len(8)) {
  f <- m1$fits[[j]]
  cf <- f$estimates$beta
  gc <- coef(g1$analyses[[j]])
  cat(sprintf("imp %d: coef rel %.3e  z-coef rel %.3e  vcov rel %.3e  ",
              j, rel(cf, gc), rel(cf[3], gc[3]),
              rel(diag(vcov(f)), diag(vcov(g1$analyses[[j]])))))
  cat(sprintf("glm default vs tight coef rel %.3e  conv %s grad %.2e\n",
              rel(coef(g1d$analyses[[j]]), gc), f$opt$convergence,
              max(abs(f$obj$gr(f$opt$par)))))
}
row <- function(x) unlist(x[c("statistic", "df1", "df2", "p", "riv")])
cat("\n## D1 and D2: frmtmb vs mice (default glm), vs mice (tight glm)\n")
fD1 <- row(anova(m1, m0, method = "D1"))
fD2 <- row(anova(m1, m0, method = "D2", use = "wald"))
fC <- row(anova(m1, constraint = c("x", "z"), method = "D1"))
mD1 <- as.numeric(mice::D1(g1d, g0d)$result)
mD2 <- as.numeric(mice::D2(g1d, g0d)$result)
mC <- as.numeric(mice::D1(g1d)$result)
tD1 <- as.numeric(mice::D1(g1, g0)$result)
tD2 <- as.numeric(mice::D2(g1, g0)$result)
tC <- as.numeric(mice::D1(g1)$result)
pr <- function(lab, f, m, t) {
  cat(sprintf("%-10s frmtmb-vs-mice %.3e  frmtmb-vs-tightmice %.3e  mice-vs-tight %.3e\n",
              lab, rel(f, m), rel(f, t), rel(m, t)))
  cat("  frmtmb ", format(f, digits = 12), "\n")
  cat("  mice   ", format(m, digits = 12), "\n")
  cat("  tight  ", format(t, digits = 12), "\n")
}
pr("D1", fD1, mD1, tD1)
pr("D2 wald", fD2, mD2, tD2)
pr("D1 constr", fC, mC, tC)

cat("\n## mitml::testModels and testEstimates on the tight glm fits\n")
tm1 <- mitml::testModels(g1$analyses, g0$analyses, method = "D1",
                         df.com = df.residual(g1$analyses[[1]]))
tm2 <- mitml::testModels(g1$analyses, g0$analyses, method = "D2")
print(tm1$test)
print(tm2$test)
sink()
