# rel085 key-table copy (lane gratia) of dev/reviews/gratia-short2-cases.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - .libPaths: c(rellib-r24, user lib) (was wt-gratia-lib, rellib-r23, user lib)
#   - added one cat("lib: frmtmb <version> from <library>") line (output only)
# ----- original script follows -----
# Reviewer, fix round 1: does gratia 0.12.1's simultaneous critical value
# match the new text ("the smooth plus the uncertainty in the overall mean,
# every other column at its column mean") on fits beyond the fixture?
.libPaths(c("C:/Users/adf44/source/r/rellib-r24",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages({library(mgcv); library(gratia); library(frmtmb)})
cat("lib: gratia", as.character(packageVersion("gratia")), "\n")
cat("lib: frmtmb", format(packageVersion("frmtmb")), "from", dirname(find.package("frmtmb")), "\n")
csc <- get("curve_sim_crit", asNamespace("frmtmb"))
nsim <- 100000L
z_of <- function(r, g) (r$crit - g) / (sqrt(2) * r$mcse)
crit_of <- function(S) csc(S, sqrt(diag(S)), nsim, 0.95, seed = 11)

one <- function(label, gm, parm, g, nd_whole) {
  sid <- which(vapply(gm$smooth, `[[`, "", "label") == parm)
  sm <- gm$smooth[[sid]]
  cs <- sm$first.para:sm$last.para
  set.seed(1)
  ci <- confint(gm, parm = parm, type = "simultaneous", data = g,
                nsim = nsim, level = 0.95)
  G <- unique(round((ci$.upper_ci - ci$.estimate) / ci$.se, 8))
  P <- PredictMat(sm, g)
  p <- length(coef(gm))
  # the text: column means, the smooth's columns in place of theirs
  Xt <- matrix(c(gm$cmX, rep(0, p - length(gm$cmX))), nrow(g), p, byrow = TRUE)
  Xt[, cs] <- P
  # smooth alone
  Xs <- matrix(0, nrow(g), p); Xs[, cs] <- P
  # whole predictor at nd_whole
  Xw <- predict.gam(gm, newdata = nd_whole, type = "lpmatrix")
  Tt <- crit_of(Xt %*% gm$Vp %*% t(Xt))
  Ts <- crit_of(Xs %*% gm$Vp %*% t(Xs))
  Tw <- crit_of(Xw %*% gm$Vp %*% t(Xw))
  se_t <- sqrt(rowSums((Xt %*% gm$Vp) * Xt))
  se_s <- sqrt(rowSums((Xs %*% gm$Vp) * Xs))
  othercm <- setdiff(seq_len(p), c(1L, cs))
  cat(sprintf("%-14s nCons=%s meanL1=%s gratia=%.4f | text=%.4f z=%+.1f se_rel=%.1e | smooth_only=%.4f z=%+.1f se_rel=%.1e | whole=%.4f z=%+.1f | max|cmX other|=%.2e\n",
              label, format(attr(sm, "nCons")), format(sm$meanL1), G,
              Tt$crit, z_of(Tt, G), max(abs(ci$.se / se_t - 1)),
              Ts$crit, z_of(Ts, G), max(abs(ci$.se / se_s - 1)),
              Tw$crit, z_of(Tw, G),
              if (length(othercm)) max(abs(gm$cmX[othercm])) else NA))
}

set.seed(5)
n <- 400
d <- data.frame(x = runif(n), z = runif(n), w = runif(n, 0.5, 2),
                o = runif(n, 1, 3),
                fac = factor(sample(c("a", "b"), n, TRUE, prob = c(0.7, 0.3))))
d$y <- sin(2 * pi * d$x) + cos(2 * pi * d$z) + (d$fac == "b") +
  log(d$o) + rnorm(n, 0, 0.5)
gx <- data.frame(x = seq(0, 1, length.out = 60))
mk <- function(...) data.frame(x = gx$x, ...)

# two smooths: the other smooth's column means are about 0
gm <- gam(y ~ s(x, k = 10) + s(z, k = 10), data = d, method = "ML")
one("two smooths", gm, "s(x)", mk(z = 0.5), mk(z = 0.5))
# intercept-free with a factor
gm <- gam(y ~ 0 + fac + s(x, k = 10), data = d, method = "ML")
one("no intercept", gm, "s(x)", mk(fac = factor("a", levels = c("a", "b"))),
    mk(fac = factor("a", levels = c("a", "b"))))
# truly intercept-free
gm <- gam(y ~ 0 + s(x, k = 10), data = d, method = "ML")
one("0 + s(x)", gm, "s(x)", gx, gx)
# numeric by: no centering constraint
d$yw <- d$w * sin(2 * pi * d$x) + rnorm(n, 0, 0.5)
gm <- gam(yw ~ s(x, by = w, k = 10), data = d, method = "ML")
one("numeric by", gm, "s(x):w", mk(w = 1), mk(w = 1))
# factor by
gm <- gam(y ~ fac + s(x, by = fac, k = 10), data = d, method = "ML")
one("factor by", gm, "s(x):faca", mk(fac = factor("a", levels = c("a", "b"))),
    mk(fac = factor("a", levels = c("a", "b"))))
# offset
gm <- gam(y ~ s(x, k = 10) + offset(log(o)), data = d, method = "ML")
one("offset", gm, "s(x)", mk(o = 2), mk(o = 2))
