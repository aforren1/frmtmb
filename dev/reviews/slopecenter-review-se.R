# Review of lane slopecenter: standard errors with the outer Hessian in
# the centered coordinates, against a Richardson reference. The
# reference is the same model on the centered, standardized column
# (x' = (x - m) / s), whose outer Hessian is taken by numDeriv's
# Richardson extrapolation of the gradient; quantities invariant to the
# column's affine change (the fixed intercept with no fixed x, fitted
# values) are compared directly, the sds and correlation through the
# delta map A = [[1, -m/s], [0, 1/s]].
# Usage: Rscript slopecenter-review-se.R <before|after> > log
args <- commandArgs(TRUE)
arm <- args[1]
lib <- c(if (arm == "after") "C:/Users/adf44/source/r/wt-slopecenter-lib",
         "C:/Users/adf44/source/r/rellib-r23",
         "C:/Users/adf44/AppData/Local/R/win-library/4.6")
.libPaths(lib)
suppressPackageStartupMessages({library(frmtmb); library(numDeriv)})
cat("lib:", find.package("frmtmb"), "\n")
ns <- asNamespace("frmtmb")

mkd <- function(seed, c0, s, fam = "gaussian") {
  set.seed(seed)
  g <- factor(rep(1:20, each = 15))
  z <- rnorm(300)
  eta <- 0.5 + rnorm(20, 0, 0.5)[g] + rnorm(20, 0, 0.5)[g] * z + 0.3 * z
  y <- if (fam == "gaussian") eta + rnorm(300) else rpois(300, exp(eta))
  data.frame(g = g, x = c0 + s * z, y = y)
}
run <- function(expr) {
  w <- character(0)
  f <- withCallingHandlers(expr, warning = function(c) {
    w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning")
  }, message = function(c) invokeRestart("muffleMessage"))
  list(fit = f, w = w)
}
rel <- function(a, b) max(abs(a - b) / abs(b))
nat <- function(t, A) {
  r <- t[3] / sqrt(1 + t[3]^2)
  S <- diag(exp(t[1:2])) %*% matrix(c(1, r, r, 1), 2) %*% diag(exp(t[1:2]))
  S <- A %*% S %*% t(A)
  c(sqrt(diag(S)), S[1, 2] / sqrt(S[1, 1] * S[2, 2]))
}
cases <- list(
  list("5074 ML default", 2, 2000, 3, y ~ 1 + (1 + x | g), list(), FALSE),
  list("5074 ML aFALSE", 2, 2000, 3, y ~ 1 + (1 + x | g),
       list(autoscale = FALSE), FALSE),
  list("5074 REML", 2, 2000, 3, y ~ 1 + (1 + x | g), list(), TRUE),
  list("5074 REML aFALSE", 2, 2000, 3, y ~ 1 + (1 + x | g),
       list(autoscale = FALSE), TRUE),
  list("5074 profile", 2, 2000, 3, y ~ 1 + (1 + x | g),
       list(profile = TRUE), FALSE),
  list("ratio5 aFALSE", 4, 5, 1, y ~ 1 + (1 + x | g),
       list(autoscale = FALSE), FALSE),
  list("ratio5 default", 4, 5, 1, y ~ 1 + (1 + x | g), list(), FALSE),
  list("ratio3 REML", 5, 3, 1, y ~ 1 + (1 + x | g), list(), TRUE),
  list("year fixed x", 6, 2000, 3, y ~ x + (1 + x | g), list(), FALSE),
  list("year quad", 7, 2000, 3, y ~ x + I(x^2) + (1 + x | g), list(), FALSE),
  list("year quad aFALSE", 7, 2000, 3, y ~ x + I(x^2) + (1 + x | g),
       list(autoscale = FALSE), FALSE)
)
# second set (argument 2 = "set2"): how far the quadratic's regression
# reaches: other seeds, REML, a year of small spread with a linear x
if (identical(args[2], "set2")) cases <- list(
  list("quad s8", 8, 2000, 3, y ~ x + I(x^2) + (1 + x | g), list(), FALSE),
  list("quad s9", 9, 2000, 3, y ~ x + I(x^2) + (1 + x | g), list(), FALSE),
  list("quad c50 s1", 10, 50, 1, y ~ x + I(x^2) + (1 + x | g), list(), FALSE),
  list("quad REML", 7, 2000, 3, y ~ x + I(x^2) + (1 + x | g), list(), TRUE),
  list("lin s0.1", 11, 2000, 0.1, y ~ x + (1 + x | g), list(), FALSE),
  list("lin s0.1 aF", 11, 2000, 0.1, y ~ x + (1 + x | g),
       list(autoscale = FALSE), FALSE)
)
for (cs in cases) {
  d <- mkd(cs[[2]], cs[[3]], cs[[4]])
  m <- mean(d$x); sx <- sd(d$x)
  dz <- d; dz$x <- (d$x - m) / sx
  ctl <- do.call(frmtmb_control, cs[[6]])
  r <- tryCatch(run(frm(cs[[5]], data = d, control = ctl, REML = cs[[7]])),
                error = function(e) list(err = conditionMessage(e)))
  if (!is.null(r$err)) { cat(cs[[1]], "ERROR", r$err, "\n"); next }
  fd <- r$fit
  ctlz <- do.call(frmtmb_control, cs[[6]][setdiff(names(cs[[6]]), "autoscale")])
  fz <- frm(cs[[5]], data = dz, control = ctlz, REML = cs[[7]])
  # Richardson Hessian of the twin's outer objective
  Hz <- numDeriv::jacobian(function(p) fz$obj$gr(p), fz$opt$par,
                           method = "Richardson")
  Hz <- (Hz + t(Hz)) / 2
  Vz <- solve(Hz)
  it <- which(names(fz$opt$par) == "theta")
  th <- fz$opt$par[it]
  A <- matrix(c(1, 0, -m / sx, 1 / sx), 2)
  J <- vapply(1:3, function(k) {
    e <- replace(numeric(3), k, 1e-6)
    (nat(th + e, A) - nat(th - e, A)) / 2e-6
  }, numeric(3))
  se_ref <- sqrt(diag(J %*% Vz[it, it] %*% t(J)))
  vd <- VarCorr(fd)$g
  se_d <- c(vd$sd[, "Est.Error"], vd$cor[1, "Est.Error", 2])
  # twin's own reported SEs, to see the Richardson reference agrees
  vz <- VarCorr(fz)$g
  se_zrep <- c(vz$sd[, "Est.Error"], vz$cor[1, "Est.Error", 2])
  # the same reference in the twin's own units (identity map)
  J0 <- vapply(1:3, function(k) {
    e <- replace(numeric(3), k, 1e-6)
    (nat(th + e, diag(2)) - nat(th - e, diag(2))) / 2e-6
  }, numeric(3))
  se_ref0 <- sqrt(diag(J0 %*% Vz[it, it] %*% t(J0)))
  se_zrep <- se_zrep / se_ref0
  se_ref0 <- rep(1, 3)
  # intercept: with no fixed x it is the same parameter. Under ML from
  # the Richardson V; under REML/profile it is inner, so the twin's report
  ib <- which(names(fz$opt$par) == "beta")
  int_ref <- if (length(ib)) sqrt(Vz[ib[1], ib[1]]) else
    fixef(fz)["Intercept", "Est.Error"]
  fx <- "x" %in% rownames(fixef(fd))
  int_d <- fixef(fd)["Intercept", "Est.Error"]
  fsd <- fitted(fd)[, "Est.Error"]
  fsz <- fitted(fz)[, "Est.Error"]
  ll <- as.numeric(logLik(fd)) - as.numeric(logLik(fz))
  if (fx && length(ib)) {
    # the fixed coefficients in x's units from the twin's Richardson V
    nb <- length(ib)
    Ab <- if (nb == 2) matrix(c(1, 0, -m / sx, 1 / sx), 2) else
      matrix(c(1, 0, 0, -m / sx, 1 / sx, 0, m^2 / sx^2, -2 * m / sx^2,
               1 / sx^2), 3)
    seb <- sqrt(diag(Ab %*% Vz[ib, ib] %*% t(Ab)))
    cat(sprintf("%-18s fixef SE rel to Richardson twin: %s\n", cs[[1]],
                paste(sprintf("%9.2e", fixef(fd)[, "Est.Error"] / seb - 1),
                      collapse = " ")))
  }
  cat(sprintf(paste("%-18s ll-twin %9.2e | int %s | sd1 %9.2e sd2 %9.2e",
                    "cor %9.2e | fitted %9.2e | twin-rep vs Rich %9.2e |",
                    "basis %s | warn %d %s\n"),
              cs[[1]], ll,
              if (fx) "   (fixed x)" else sprintf("%9.2e", int_d / int_ref - 1),
              se_d[1] / se_ref[1] - 1, se_d[2] / se_ref[2] - 1,
              se_d[3] / se_ref[3] - 1, rel(fsd, fsz),
              rel(se_zrep, se_ref0),
              if (arm == "after") !is.null(ns$outer_re_basis(fd)) else "-",
              length(r$w), substr(paste(r$w, collapse = " || "), 1, 200)))
}
