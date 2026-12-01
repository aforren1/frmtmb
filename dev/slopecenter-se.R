# Lane slopecenter, item 5074 (and 5045's warnings on the same fits):
# standard errors of the default fit against the same model on the
# centered, standardized column (Z), which is the reference: in exact
# arithmetic every standard error below is invariant to that affine
# change of the column. Per case: the fixed intercept's (and x's) SE,
# the fitted values' SEs (largest relative difference), the
# hypothesis() Est.Error, the VarCorr() sd and correlation SEs against
# the delta method on Z's covariance of its theta (the covariance map
# A = [[1, -m/s], [0, 1/s]]), and every warning of the default fit.
# Usage: Rscript dev/slopecenter-se.R <before|after>
a <- commandArgs(TRUE)
arm <- a[1]
stopifnot(arm %in% c("before", "after"))
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm", arm, "lib:", dirname(find.package("frmtmb")), "\n")
mk <- function(seed, s, c0, fam = "gau") {
  set.seed(seed)
  g <- factor(rep(1:20, each = 15))
  z <- stats::rnorm(300)
  eta <- 0.5 + stats::rnorm(20, 0, 0.5)[g] +
    stats::rnorm(20, 0, 0.5)[g] * z + 0.3 * z
  y <- if (fam == "gau") eta + stats::rnorm(300) else
    stats::rpois(300, exp(eta))
  data.frame(g = g, x = c0 + s * z, y = y)
}
rel <- function(a, b) max(abs(as.numeric(a) - as.numeric(b))) /
  max(abs(as.numeric(b)))
grab <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, conditionMessage(x))
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
  list(v = v, w = w)
}
cases <- list(
  list("year s3 seed2 int (5074)", 2, 3, 2000, y ~ 1 + (1 + x | g), "gau"),
  list("year s3 seed2 fix", 2, 3, 2000, y ~ x + (1 + x | g), "gau"),
  list("year s3 seed1 int", 1, 3, 2000, y ~ 1 + (1 + x | g), "gau"),
  list("year s1 seed3 int", 3, 1, 2000, y ~ 1 + (1 + x | g), "gau"),
  list("5+0.1z seed1 int", 1, 0.1, 5, y ~ 1 + (1 + x | g), "gau"),
  list("age 40+10z fix", 1, 10, 40, y ~ x + (1 + x | g), "gau"),
  list("pois year seed2 int", 2, 3, 2000, y ~ 1 + (1 + x | g), "pois"))
for (cs in cases) {
  d <- mk(cs[[2]], cs[[3]], cs[[4]], cs[[6]])
  fam <- if (cs[[6]] == "gau") gaussian() else poisson()
  fo <- cs[[5]]
  m <- mean(d$x)
  sx <- stats::sd(d$x)
  dz <- d
  dz$x <- (d$x - m) / sx
  gd <- grab(frm(fo, data = d, family = fam))
  gz <- grab(frm(fo, data = dz, family = fam))
  fd <- gd$v
  fz <- gz$v
  cat(sprintf("\n== %s : engaged %s ; ll D - Z %.3g ; D warnings %d ; Z warnings %d\n",
              cs[[1]], isTRUE(fd$autoscaled),
              as.numeric(logLik(fd)) - as.numeric(logLik(fz)),
              length(gd$w), length(gz$w)))
  for (w in gd$w) cat("   D warns:", substr(gsub("\n", " ", w), 1, 150), "\n")
  fe_d <- fixef(fd)
  fe_z <- fixef(fz)
  if ("x" %in% rownames(fe_d)) {
    Vz <- vcov(fz)[c("Intercept", "x"), c("Intercept", "x")]
    B <- matrix(c(1, 0, -m / sx, 1 / sx), 2)
    seb <- sqrt(diag(B %*% Vz %*% t(B)))
    cat(sprintf("  fixef SE D/Z - 1: Intercept %.3g ; x %.3g\n",
                fe_d["Intercept", "Est.Error"] / seb[1] - 1,
                fe_d["x", "Est.Error"] / seb[2] - 1))
  } else {
    cat(sprintf("  fixef SE D/Z - 1: Intercept %.3g\n",
                fe_d["Intercept", "Est.Error"] /
                  fe_z["Intercept", "Est.Error"] - 1))
  }
  cat(sprintf("  fitted SE max rel %.3g ; fitted est max rel %.3g\n",
              rel(fitted(fd)[, "Est.Error"], fitted(fz)[, "Est.Error"]),
              rel(fitted(fd)[, "Estimate"], fitted(fz)[, "Estimate"])))
  hd <- suppressWarnings(hypothesis(fd, "Intercept > 0"))$hypothesis
  hz <- suppressWarnings(hypothesis(fz, "Intercept > 0"))$hypothesis
  if (!"x" %in% rownames(fe_d)) {
    cat(sprintf("  hypothesis Est.Error D %.6g Z %.6g\n",
                hd$Est.Error[1], hz$Est.Error[1]))
  }
  # VarCorr() SEs against the delta method on Z's theta covariance
  vd <- suppressWarnings(VarCorr(fd))$g
  th <- fz$opt$par[names(fz$opt$par) == "theta"]
  V <- frmtmb:::sdr_of(fz)$cov.fixed
  it <- which(names(fz$opt$par) == "theta")
  Vt <- V[it, it]
  A <- matrix(c(1, 0, -m / sx, 1 / sx), 2)
  nat <- function(t) {
    sdz <- exp(t[1:2])
    r <- t[3] / sqrt(1 + t[3]^2)
    S <- A %*% (diag(sdz) %*% matrix(c(1, r, r, 1), 2) %*% diag(sdz)) %*% t(A)
    c(sqrt(diag(S)), S[1, 2] / sqrt(S[1, 1] * S[2, 2]))
  }
  n0 <- nat(th)
  J <- sapply(1:3, function(k) {
    h <- 1e-6
    e <- replace(numeric(3), k, h)
    (nat(th + e) - nat(th - e)) / (2 * h)
  })
  se_ref <- sqrt(diag(J %*% Vt %*% t(J)))
  se_d <- c(vd$sd[, "Est.Error"], vd$cor[1, "Est.Error", 2])
  est_d <- c(vd$sd[, "Estimate"], vd$cor[1, "Estimate", 2])
  cat(sprintf("  VarCorr est D vs mapped Z rel: sd %.3g %.3g cor %.3g (cor %.10f)\n",
              est_d[1] / n0[1] - 1, est_d[2] / n0[2] - 1,
              (1 + est_d[3] * sign(n0[3])) / (1 + abs(n0[3])) - 1, n0[3]))
  cat(sprintf("  VarCorr SE D / delta(Z) - 1: sd_int %.3g sd_x %.3g cor %.3g (cor SE D %.3g, ref %.3g)\n",
              se_d[1] / se_ref[1] - 1, se_d[2] / se_ref[2] - 1,
              se_d[3] / se_ref[3] - 1, se_d[3], se_ref[3]))
}
cat("DONE\n")
