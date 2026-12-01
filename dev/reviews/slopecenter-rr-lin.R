# Re-review of lane slopecenter (route b): y ~ x + (1 + x | g) with
# x = 2000 + s z for s from 3 down to 0.01 (a decimal date over months):
# is route b engaged, and where do the SEs lose digits? Reference: the
# same model on the standardized column, Richardson Hessian (numDeriv),
# fixed coefficients mapped to x's units, fitted SEs of the twin.
# Usage: Rscript slopecenter-rr-lin.R [before|after]
arm <- commandArgs(TRUE)[1]
if (is.na(arm)) arm <- "after"
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb); library(numDeriv)})
ns <- asNamespace("frmtmb")
cat("lib:", find.package("frmtmb"), "\n")
mkd <- function(seed, c0, s) {
  set.seed(seed)
  g <- factor(rep(1:20, each = 15))
  z <- rnorm(300)
  eta <- 0.5 + rnorm(20, 0, 0.5)[g] + rnorm(20, 0, 0.5)[g] * z + 0.3 * z
  data.frame(g = g, x = c0 + s * z, y = eta + rnorm(300))
}
rel <- function(a, b) max(abs(a - b) / abs(b))
# the theta of Sigma = M M' (a copy of the lane's autoscale_root_theta(),
# us kind, so the before arm can run it)
root_th <- function(M) {
  R <- qr.R(qr(t(M)))
  L <- t(ifelse(diag(R) < 0, -1, 1) * R)
  sds <- sqrt(rowSums(L^2))
  Lu <- L / diag(L)
  c(log(sds), Lu[lower.tri(Lu)])
}
for (s in c(3, 1, 0.3, 0.1, 0.03, 0.01)) for (seed in c(11, 12)) {
  d <- mkd(seed, 2000, s)
  m <- mean(d$x); sx <- sd(d$x)
  dz <- d; dz$x <- (d$x - m) / sx
  w <- character(0)
  fd <- withCallingHandlers(frm(y ~ x + (1 + x | g), data = d),
    warning = function(c) { w <<- c(w, conditionMessage(c))
                            invokeRestart("muffleWarning") },
    message = function(c) invokeRestart("muffleMessage"))
  fz <- frm(y ~ x + (1 + x | g), data = dz)
  Hz <- numDeriv::jacobian(function(p) fz$obj$gr(p), fz$opt$par,
                           method = "Richardson")
  Vz <- solve((Hz + t(Hz)) / 2)
  # the twin's outer parameters to the user's, by the exact map: beta by
  # A, theta by Sigma = T Sigma' T' (T = [[1, -m/s], [0, 1/s]])
  Tm <- matrix(c(1, 0, -m / sx, 1 / sx), 2)
  pz <- fz$opt$par
  ib <- which(names(pz) == "beta"); it <- which(names(pz) == "theta")
  stopifnot(length(ib) == 2, length(it) == 3)
  raw <- function(v) {
    b <- v[ib]; th <- v[it]
    out <- v
    out[ib] <- c(b[1] - b[2] * m / sx, b[2] / sx)
    M <- exp(th[1:2]) * ns$us_chol_L(th[3], 2)
    out[it] <- root_th(Tm %*% M)
    out
  }
  J <- jacobian(raw, pz)
  Vref <- J %*% Vz %*% t(J)
  Vd <- ns$sdr_of(fd)$cov.fixed
  se_d <- sqrt(diag(Vd)); se_r <- sqrt(diag(Vref))
  pp <- fd$opt$prefit_point
  fe <- fixef(fd)[, "Est.Error"]
  nd <- data.frame(x = range(d$x), g = NA)
  ndz <- nd; ndz$x <- (nd$x - m) / sx
  pse <- rel(predict(fd, newdata = nd, re_formula = NA)[, "Est.Error"],
             predict(fz, newdata = ndz, re_formula = NA)[, "Est.Error"])
  cat(sprintf("s %-5g seed %d rb %-5s ll-twin %+.2e | cov.fixed SE / ref - 1: %s | fixef SE %s | fitted SE %.2e | pop pred SE %.2e | warn %d %s\n",
              s, seed, !is.null(pp), as.numeric(logLik(fd)) - as.numeric(logLik(fz)),
              paste(sprintf("%+.1e", se_d / se_r - 1), collapse = " "),
              paste(sprintf("%+.1e", fe / se_r[ib] - 1), collapse = " "),
              rel(fitted(fd)[, "Est.Error"], fitted(fz)[, "Est.Error"]), pse,
              length(w), substr(paste(w, collapse = " || "), 1, 120)))
}
