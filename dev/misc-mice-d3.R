# D3 of frmtmb against mice::D3() and mitml::testModels(method = "D3"),
# now that mice 3.20.0 plugs the pooled nuisance parameters in for lm
# and gaussian glm. Poisson (no nuisance parameter) and gaussian (sigma
# pooled: frmtmb on log sigma, mice on sigma^2).
# Usage: Rscript misc-mice-d3.R <arm> <out>
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
out <- a[2]
.libPaths(c(if (arm == "320") "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
sink(out)
cat("mice", as.character(packageVersion("mice")), "mitml",
    as.character(packageVersion("mitml")), "frmtmb",
    as.character(packageVersion("frmtmb")), dirname(find.package("frmtmb")),
    "\n")
rel <- function(a, b) abs(unname(a) / unname(b) - 1)
row <- function(x) unlist(x[c("statistic", "df1", "df2", "p", "riv")])
bfgs <- function(par, fn, gr, lower, upper, control) {
  r <- stats::optim(par, fn, gr, method = "BFGS",
                    control = list(reltol = 1e-15, maxit = 1000))
  list(par = r$par, objective = r$value, convergence = r$convergence,
       message = "")
}
ctl <- frmtmb_control(optimizer = bfgs)
tight <- glm.control(epsilon = 1e-14, maxit = 100)
show <- function(lab, f, mi, mt) {
  cat(lab, "\n  frmtmb ", format(f, digits = 10),
      "\n  mice   ", format(mi, digits = 10),
      "\n  mitml  ", format(mt, digits = 10),
      "\n  rel frmtmb/mice ", format(rel(f, mi), digits = 3),
      "\n  rel frmtmb/mitml", format(rel(f, mt), digits = 3),
      "\n  rel mice/mitml  ", format(rel(mi, mt), digits = 3), "\n")
}
# poisson, the test's data
set.seed(9)
n <- 200
dp <- data.frame(x = rnorm(n), z = rnorm(n))
dp$y <- rpois(n, exp(0.3 + 0.4 * dp$x + 0.2 * dp$z))
dp$x[runif(n) < 0.2] <- NA
imp <- mice::mice(dp, m = 8, seed = 3, printFlag = FALSE)
cmp <- mice::complete(imp, "all")
m1 <- frm_multiple(bf(y ~ x + z) + poisson(), data = cmp, control = ctl)
m0 <- frm_multiple(bf(y ~ x) + poisson(), data = cmp, control = ctl)
g1 <- with(imp, glm(y ~ x + z, family = poisson, control = tight))
g0 <- with(imp, glm(y ~ x, family = poisson, control = tight))
# mitml has no D3 for glm
tm <- list(test = rep(NA_real_, 5))
show("poisson D3", row(anova(m1, m0, method = "D3")),
     as.numeric(mice::D3(g1, g0)$result), as.numeric(tm$test))
# gaussian, lm
set.seed(73)
dd <- data.frame(x = rnorm(n))
dd$z <- rnorm(n, 0.4 * dd$x, 1)
dd$y <- rnorm(n, 1 + 0.5 * dd$x + 0.3 * dd$z, 1)
dd$x[runif(n) < 0.25] <- NA
impg <- mice::mice(dd, m = 6, seed = 5, printFlag = FALSE)
cg <- mice::complete(impg, "all")
f1 <- frm_multiple(bf(y ~ x + z) + gaussian(), data = cg, control = ctl)
f0 <- frm_multiple(bf(y ~ x) + gaussian(), data = cg, control = ctl)
l1 <- with(impg, lm(y ~ x + z))
l0 <- with(impg, lm(y ~ x))
tml <- mitml::testModels(l1$analyses, l0$analyses, method = "D3")
show("gaussian lm D3", row(anova(f1, f0, method = "D3")),
     as.numeric(mice::D3(l1, l0)$result), as.numeric(tml$test))
# frmtmb's D3 with the pooled sigma^2 instead of the pooled log sigma:
# evaluate each imputation's gaussian log-likelihood by hand at both
dev_at <- function(mf, form, scale) {
  P <- vapply(mf$fits, function(f) f$opt$par,
              numeric(length(mf$fits[[1]]$opt$par)))
  nms <- names(mf$fits[[1]]$opt$par)
  b <- rowMeans(P[nms == "beta", , drop = FALSE])
  ls <- P[nms == "betad", ]
  sig <- if (scale == "log") exp(mean(ls)) else sqrt(mean(exp(2 * ls)))
  vapply(seq_along(mf$fits), function(i) {
    X <- stats::model.matrix(form, cg[[i]])
    -2 * sum(stats::dnorm(cg[[i]]$y, as.vector(X %*% b), sig, log = TRUE))
  }, 0)
}
m <- 6
k <- 1
devM <- mean(vapply(f0$fits, function(f) 2 * f$opt$objective, 0) -
               vapply(f1$fits, function(f) 2 * f$opt$objective, 0))
for (sc in c("log", "var")) {
  devL <- mean(dev_at(f0, ~ x, sc) - dev_at(f1, ~ x + z, sc))
  r <- (m + 1) / (k * (m - 1)) * (devM - devL)
  cat(sprintf("hand D3, sigma pooled on the %s scale: stat %.10g riv %.10g\n",
              sc, devL / (k * (1 + r)), r))
}
sink()
