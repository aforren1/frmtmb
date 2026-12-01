# rel085 key-table copy (lane gratia) of dev/gratia-fac-seeds2.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - .libPaths: c(<gratia lib unless user>, rellib-r24, user lib) (was the same with wt-gratia-lib, rellib-r23); the queue passes user
# ----- original script follows -----
# Lane gratia, fix round 1 (second form: the grid carries fac = "a",
# because gratia 0.11.2 needs every model variable in data): the two
# assertions of "beside another term
# gratia holds it at its column mean" over 20 seed pairs
# (curve_sim_crit seed 100 + k, gratia after set.seed(200 + k)), plus
# frm_curve() itself at each level of fac once, nsim = 100000.
# Usage: Rscript dev/gratia-fac-seeds2.R <gratia-lib or "user">
args <- commandArgs(TRUE)
user <- "C:/Users/adf44/AppData/Local/R/win-library/4.6"
.libPaths(c(if (args[1] != "user") args[1],
            "C:/Users/adf44/source/r/rellib-r24", user))
suppressPackageStartupMessages({
  library(mgcv)
  loadNamespace("gratia")
  library(frmtmb)
})
cat("lib: gratia", format(packageVersion("gratia")),
    dirname(find.package("gratia")), "\n")
cat("lib: frmtmb", format(packageVersion("frmtmb")),
    dirname(find.package("frmtmb")), "\n")
set.seed(3)
n <- 400
d <- data.frame(x = stats::runif(n),
                fac = factor(sample(c("a", "b"), n, TRUE,
                                    prob = c(0.8, 0.2))))
d$y <- sin(2 * pi * d$x) + 2 * (d$fac == "b") + stats::rnorm(n, 0, 0.5)
gm <- mgcv::gam(y ~ fac + s(x, k = 10), data = d, method = "ML")
g <- data.frame(x = seq(0, 1, length.out = 60))
sm <- gm$smooth[[1L]]
nsim <- 100000L
csc <- frmtmb:::curve_sim_crit
gf <- data.frame(x = g$x, fac = factor("a", levels = c("a", "b")))
# 0.12.1 reads only the smooth's variable: the same seed with and
# without fac in data must give the same critical value
if (packageVersion("gratia") >= "0.12.1") {
  one <- function(dd) {
    set.seed(1)
    ci <- stats::confint(gm, parm = "s(x)", type = "simultaneous",
                         data = dd, nsim = nsim, level = 0.95)
    unique(round((ci$.upper_ci - ci$.estimate) / ci$.se, 8))
  }
  cat(sprintf("FACDATA without=%.8f with=%.8f identical=%s\n", one(g),
              one(gf), identical(one(g), one(gf))))
}
cat(sprintf("CMX %s\n", paste(format(gm$cmX[1:2], digits = 4),
                              collapse = " ")))
Xcm <- matrix(gm$cmX, nrow(g), length(coef(gm)), byrow = TRUE)
Xcm[, sm$first.para:sm$last.para] <- mgcv::PredictMat(sm, g)
Scm <- Xcm %*% gm$Vp %*% t(Xcm)
lev_S <- lapply(c(a = "a", b = "b"), function(l) {
  nd <- data.frame(x = g$x, fac = factor(l, levels = c("a", "b")))
  X <- mgcv::predict.gam(gm, newdata = nd, type = "lpmatrix")
  X %*% gm$Vp %*% t(X)
})
for (k in 1:20) {
  cm <- csc(Scm, sqrt(diag(Scm)), nsim, 0.95, seed = 100 + k)
  ab <- vapply(lev_S, function(S) {
    csc(S, sqrt(diag(S)), nsim, 0.95, seed = 100 + k)$crit
  }, numeric(1))
  set.seed(200 + k)
  ci <- stats::confint(gm, parm = "s(x)", type = "simultaneous", data = gf,
                       nsim = nsim, level = 0.95)
  th <- unique(round((ci$.upper_ci - ci$.estimate) / ci$.se, 8))
  u <- sqrt(2) * cm$mcse
  cat(sprintf(paste0("SEED k=%02d cm=%.5f at_a=%.5f at_b=%.5f theirs=%.5f ",
                     "z_cm=%+.2f z_a=%+.2f z_b=%+.2f a1=%s a2=%s\n"),
              k, cm$crit, ab[["a"]], ab[["b"]], th, (th - cm$crit) / u,
              (th - ab[["a"]]) / u, (th - ab[["b"]]) / u,
              abs(cm$crit - th) < 4 * u, th - ab[["b"]] > 4 * u))
}
fit <- frm(bf(y ~ fac + s(x, k = 10)), family = gaussian(), data = d)
for (l in c("a", "b")) {
  nd <- data.frame(x = g$x, fac = factor(l, levels = c("a", "b")))
  cv <- frm_curve(fit, newdata = nd, nsim = nsim, seed = 11)
  cat(sprintf("FRM_CURVE fac=%s crit_sim=%.5f\n", l, unique(cv$.crit_sim)))
}
