# Reviewer probe for lane gratia. Usage: Rscript gratia-short-probe.R <gratia-lib or "">
# Puts the given gratia library first, frmtmb from the lane library.
a <- commandArgs(trailingOnly = TRUE)
glib <- if (length(a) && nzchar(a[1])) a[1] else NULL
.libPaths(c(glib, "C:/Users/adf44/source/r/wt-gratia-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages({library(mgcv); library(gratia); library(frmtmb)})
cat("lib: gratia", as.character(packageVersion("gratia")), dirname(find.package("gratia")), "\n")
cat("lib: frmtmb", as.character(packageVersion("frmtmb")), dirname(find.package("frmtmb")), "\n")
csc <- get("curve_sim_crit", asNamespace("frmtmb"))
fm <- formals(gratia:::derivatives.gam)
cat("FORMALS derivatives eps =", deparse(fm$eps), "\n")
fd <- formals(gratia:::difference_smooths.gam)
cat("FORMALS difference_smooths group_means =", deparse(fd$group_means), "\n")

nsim <- 100000L
gcrit <- function(gm, g, seed) {
  set.seed(seed)
  ci <- stats::confint(gm, parm = "s(x)", type = "simultaneous", data = g,
                       nsim = nsim, level = 0.95)
  u <- unique(round((ci$.upper_ci - ci$.estimate) / ci$.se, 8))
  list(crit = u, se = ci$.se)
}

## 1. the test fixture
set.seed(7)
d <- data.frame(x = sort(runif(300)))
d$y <- 2 * sin(pi * d$x) + 0.6 * d$x + rnorm(300, 0, 0.4)
gm <- gam(y ~ s(x, k = 10), data = d, method = "ML")
g <- data.frame(x = seq(0, 1, length.out = 60))
sm <- gm$smooth[[1L]]; cs <- sm$first.para:sm$last.para
Cg <- PredictMat(sm, g)
Xp <- predict.gam(gm, newdata = g, type = "lpmatrix")
Sfull <- Xp %*% gm$Vp %*% t(Xp); div <- sqrt(diag(Sfull))
Ssm <- Cg %*% gm$Vp[cs, cs] %*% t(Cg)
C <- csc(Sfull, div, nsim, 0.95, seed = 11)
A <- csc(Ssm, div, nsim, 0.95, seed = 11)
B <- csc(Ssm, sqrt(diag(Ssm)), nsim, 0.95, seed = 11)
tol <- 4 * sqrt(2) * C$mcse
cat(sprintf("FIX C=%.5f A=%.5f B=%.5f mcseC=%.5f tol=%.5f\n", C$crit, A$crit, B$crit, C$mcse, tol))
for (s in c(1, 2)) {
  th <- gcrit(gm, g, s)
  cat(sprintf("FIX gratia seed=%d crit=%.5f  |C-g|<tol:%s  |A-g|>tol:%s  |B-g|<tol:%s  se_vs_full=%.2e\n",
              s, th$crit, abs(C$crit - th$crit) < tol, abs(A$crit - th$crit) > tol,
              abs(B$crit - th$crit) < tol, max(abs(th$se / div - 1))))
}

## 2. a fit with another term: gratia's design holds it at its column mean,
## frm_curve() holds it at whatever newdata says
set.seed(3)
n <- 400
d2 <- data.frame(x = runif(n), fac = factor(sample(c("a", "b"), n, TRUE, prob = c(0.8, 0.2))))
d2$y <- sin(2 * pi * d2$x) + 2 * (d2$fac == "b") + rnorm(n, 0, 0.5)
gm2 <- gam(y ~ fac + s(x, k = 10), data = d2, method = "ML")
g2 <- data.frame(x = seq(0, 1, length.out = 60))
th2 <- gcrit(gm2, g2, 1)
for (lev in c("a", "b")) {
  nd <- data.frame(x = g2$x, fac = factor(lev, levels = c("a", "b")))
  X2 <- predict.gam(gm2, newdata = nd, type = "lpmatrix")
  S2 <- X2 %*% gm2$Vp %*% t(X2)
  r <- csc(S2, sqrt(diag(S2)), nsim, 0.95, seed = 11)
  cat(sprintf("FAC newdata fac=%s whole-predictor crit=%.5f mcse=%.5f gratia=%.5f diff_in_sqrt2mcse=%.1f se_ratio_range=[%.3f, %.3f]\n",
              lev, r$crit, r$mcse, th2$crit, (r$crit - th2$crit) / (sqrt(2) * r$mcse),
              min(th2$se / sqrt(diag(S2))), max(th2$se / sqrt(diag(S2)))))
}
# gratia's own design on this fit: column means, smooth columns replaced
Xcm <- matrix(gm2$cmX, nrow(g2), length(coef(gm2)), byrow = TRUE)
sm2 <- gm2$smooth[[1L]]; cs2 <- sm2$first.para:sm2$last.para
Xcm[, cs2] <- PredictMat(sm2, g2)
Scm <- Xcm %*% gm2$Vp %*% t(Xcm)
r <- csc(Scm, sqrt(diag(Scm)), nsim, 0.95, seed = 11)
cat(sprintf("FAC column-mean design crit=%.5f gratia=%.5f diff_in_sqrt2mcse=%.1f se_vs=%.2e cmX=%s\n",
            r$crit, th2$crit, (r$crit - th2$crit) / (sqrt(2) * r$mcse),
            max(abs(th2$se / sqrt(diag(Scm)) - 1)), paste(round(gm2$cmX[1:2], 4), collapse = ",")))

## 3. frm_curve() itself on the fixture, and on the factor fit at fac = "b"
fit <- frm(bf(y ~ s(x, k = 10)), family = gaussian(), data = d)
cv <- frm_curve(fit, newdata = g, nsim = nsim, seed = 11)
cat(sprintf("FRM fixture crit_sim=%.5f\n", unique(cv$.crit_sim)))
fit2 <- frm(bf(y ~ fac + s(x, k = 10)), family = gaussian(), data = d2)
for (lev in c("a", "b")) {
  nd <- data.frame(x = g2$x, fac = factor(lev, levels = c("a", "b")))
  cv2 <- frm_curve(fit2, newdata = nd, nsim = nsim, seed = 11)
  cat(sprintf("FRM factor fit fac=%s crit_sim=%.5f gratia=%.5f\n", lev, unique(cv2$.crit_sim), th2$crit))
}
