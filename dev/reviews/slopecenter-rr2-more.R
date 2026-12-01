# Second re-review of lane slopecenter, follow-ups to slopecenter-rr2-readers:
#  (a) coef() on y ~ x + (1 + x | g) with a year: does it run?
#  (b) a prior on class b: is frmtmb_joint_lossy said on fits whose
#      readers are accurate (x = 2000 + s z at s = 3, 30, 300)?
#  (c) a fit at the maximum without route (b) (route b off in the
#      session): cov.fixed against the twin's Richardson Hessian mapped
#      exactly, so the loss of 4.9e-3 in fitted() SEs at s = 1 is placed
#  (d) the quadratic in a year (repaired covariance, cov_fixed_prop):
#      every reader against the twin, and the probe
# Usage: Rscript slopecenter-rr2-more.R <before|after>
arm0 <- commandArgs(TRUE)[1]
setwd("C:/Users/adf44/source/r/frmtmb-wt-slopecenter")
.libPaths(c(if (arm0 == "after") "C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb); library(numDeriv)})
ns <- asNamespace("frmtmb")
cat("lib:", find.package("frmtmb"), "\n")
mkd <- function(seed, s) {
  set.seed(seed)
  g <- factor(rep(1:20, each = 15))
  z <- rnorm(300)
  eta <- 0.5 + rnorm(20, 0, 0.5)[g] + rnorm(20, 0, 0.5)[g] * z + 0.3 * z
  data.frame(g = g, x = 2000 + s * z, y = eta + rnorm(300))
}
rel <- function(a, b) max(abs(a - b) / abs(b))
quiet <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(tryCatch(expr, error = function(e) e),
    warning = function(c) { w <<- c(w, conditionMessage(c))
                            invokeRestart("muffleWarning") },
    message = function(c) invokeRestart("muffleMessage"))
  list(v = v, w = w)
}
cat("\n(a) coef()\n")
d <- mkd(11, 1)
f <- frm(y ~ x + (1 + x | g), data = d)
r <- quiet(coef(f))
cat("coef(f):", if (inherits(r$v, "error")) paste("ERROR", conditionMessage(r$v)) else
  paste("ok, dims", paste(dim(r$v$g), collapse = "x")), "\n")
if (!inherits(r$v, "error")) print(dimnames(r$v$g))
r2 <- quiet(coef(frm(y ~ x + (1 + x | g), data = transform(d, x = x - 2000))))
cat("coef() of the same model on x - 2000:", if (inherits(r2$v, "error"))
  paste("ERROR", conditionMessage(r2$v)) else "ok", "\n")
if (arm0 != "after") quit("no")

cat("\n(b) a prior on class b, larger spreads\n")
for (s in c(3, 30, 300)) for (seed in c(11, 12)) {
  d <- mkd(seed, s)
  dz <- d; dz$x <- (d$x - mean(d$x)) / sd(d$x)
  pr <- prior(normal(0, 100), class = b)
  f <- quiet(frm(y ~ x + (1 + x | g), data = d, prior = pr))$v
  fz <- frm(y ~ x + (1 + x | g), data = dz, prior = pr)
  rf <- quiet(fitted(f)[, "Est.Error"])
  cat(sprintf("s %-4g seed %d ratio %.0f basis %-5s fitted SE rel %.1e | lossy warning %s\n",
              s, seed, sqrt(mean(d$x^2)) / sd(d$x), !is.null(ns$outer_re_basis(f)),
              rel(rf$v, fitted(fz)[, "Est.Error"]),
              any(grepl("joint covariance of this fit", rf$w))))
}

cat("\n(c) without route (b): cov.fixed against the Richardson twin\n")
root_th <- function(M) {
  R <- qr.R(qr(t(M)))
  L <- t(ifelse(diag(R) < 0, -1, 1) * R)
  sds <- sqrt(rowSums(L^2))
  Lu <- L / diag(L)
  c(log(sds), Lu[lower.tri(Lu)])
}
old <- get("autoscale_route_b", envir = ns)
for (rb in c(TRUE, FALSE)) {
  if (!rb) {
    unlockBinding("autoscale_route_b", ns)
    assign("autoscale_route_b", function(...) NULL, envir = ns)
    lockBinding("autoscale_route_b", ns)
  }
  for (s in c(3, 1, 0.3)) for (seed in c(11, 12)) {
    d <- mkd(seed, s)
    m <- mean(d$x); sx <- sd(d$x)
    dz <- d; dz$x <- (d$x - m) / sx
    f <- quiet(frm(y ~ x + (1 + x | g), data = d))$v
    fz <- frm(y ~ x + (1 + x | g), data = dz)
    Hz <- numDeriv::jacobian(function(p) fz$obj$gr(p), fz$opt$par,
                             method = "Richardson")
    Vz <- solve((Hz + t(Hz)) / 2)
    pz <- fz$opt$par
    ib <- which(names(pz) == "beta"); it <- which(names(pz) == "theta")
    Tm <- matrix(c(1, 0, -m / sx, 1 / sx), 2)
    raw <- function(v) {
      out <- v
      b <- v[ib]
      out[ib] <- c(b[1] - b[2] * m / sx, b[2] / sx)
      M <- exp(v[it][1:2]) * ns$us_chol_L(v[it][3], 2)
      out[it] <- root_th(Tm %*% M)
      out
    }
    J <- numDeriv::jacobian(raw, pz)
    se_r <- sqrt(diag(J %*% Vz %*% t(J)))
    se_d <- sqrt(diag(ns$sdr_of(f)$cov.fixed))
    fe <- quiet(rel(fitted(f)[, "Est.Error"], fitted(fz)[, "Est.Error"]))
    cat(sprintf("route b %-5s s %-4g seed %d prefit_point %-5s ll-twin %+.1e | cov.fixed SE rel %s | fitted SE %.1e | warn %d\n",
                rb, s, seed, !is.null(f$opt$prefit_point),
                as.numeric(logLik(f)) - as.numeric(logLik(fz)),
                paste(sprintf("%+.1e", se_d / se_r - 1), collapse = " "),
                fe$v, length(fe$w)))
  }
}
unlockBinding("autoscale_route_b", ns)
assign("autoscale_route_b", old, envir = ns)
lockBinding("autoscale_route_b", ns)

cat("\n(d) the quadratic in a year (repaired covariance)\n")
for (seed in 7:9) {
  set.seed(seed)
  g <- factor(rep(1:20, each = 15))
  z <- rnorm(300)
  eta <- 0.5 + rnorm(20, 0, 0.5)[g] + rnorm(20, 0, 0.5)[g] * z + 0.3 * z
  d <- data.frame(g = g, x = 2000 + 3 * z, y = eta + rnorm(300))
  dz <- d; dz$x <- (d$x - mean(d$x)) / sd(d$x)
  fo <- y ~ x + I(x^2) + (1 + x | g)
  f <- quiet(frm(fo, data = d))$v
  fz <- frm(fo, data = dz)
  sdr <- ns$sdr_of(f)
  fe <- quiet(rel(fitted(f)[, "Est.Error"], fitted(fz)[, "Est.Error"]))
  ca <- as.data.frame(ranef(f, condVar = TRUE))
  cz <- as.data.frame(ranef(fz, condVar = TRUE))
  sc <- grep("condsd", names(ca), value = TRUE)[1]
  tm <- grep("term|coef", names(ca), value = TRUE)[1]
  cs <- rel(ca[[sc]][ca[[tm]] == "x"] * sd(d$x), cz[[sc]][cz[[tm]] == "x"])
  cat(sprintf("seed %d prefit_point %-5s cov_fixed_prop %-5s joint_root %-5s probe %s | fitted SE %.1e condsd(slope) %.1e | warn %d\n",
              seed, !is.null(f$opt$prefit_point), !is.null(sdr$cov_fixed_prop),
              !is.null(sdr$joint_root),
              format(signif(f$cache$joint_probe_loss %||% NA, 2)), fe$v, cs,
              length(fe$w)))
}
