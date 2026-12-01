# Review of lane slopecenter, finding on the remaining false warnings:
# is the user's objective noisy along the centered coordinates near a
# singular Sigma (the lane's measured cause), while the same model on
# the centered column is smooth? Fits of slopecenter-review-oos.R that
# the default brought to the maximum and that warned (fac 505, us3 501,
# nested 503) and one that did not (two_slopes 501).
# Noise: the objective at q = k h along each centered theta coordinate
# (k = -6..6, h = 1e-5), minus its least-squares quadratic; the sd of
# the residual, against the same along the twin's theta.
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", find.package("frmtmb"), "\n")
src <- readLines("dev/reviews/slopecenter-review-oos.R")
# mk(), forms and std() only
eval(parse(text = src[grep("^mk <- function", src):
                        (grep("^run <- function", src) - 1)]))
noise_along <- function(fn, at, dirs, h = 1e-5) {
  k <- -6:6
  vapply(seq_len(ncol(dirs)), function(j) {
    v <- vapply(k, function(i) fn(at + i * h * dirs[, j]), 0)
    r <- stats::lm.fit(cbind(1, k, k^2), v)$residuals
    stats::sd(r)
  }, 0)
}
for (cs in list(c("fac", 505), c("us3", 501), c("nested", 503),
                c("two_slopes", 501), c("fac", 502))) {
  design <- cs[1]; seed <- as.integer(cs[2])
  d <- mk(design, seed)
  w <- character(0)
  fit <- withCallingHandlers(frm(forms[[design]], data = d),
    warning = function(c) { w <<- c(w, conditionMessage(c))
                            invokeRestart("muffleWarning") },
    message = function(c) invokeRestart("muffleMessage"))
  fz <- frm(forms[[design]], data = std(d, design))
  U <- ns$outer_re_basis(fit)
  p <- fit$opt$par
  cat("\n==", design, seed, "ll - twin", signif(as.numeric(logLik(fit)) -
                                                  as.numeric(logLik(fz)), 3),
      "warnings", length(w), "\n")
  if (is.null(U)) { cat("no basis\n"); next }
  rc <- ns$outer_re_coords(U, p)
  pos <- unlist(lapply(attr(U, "blocks"), `[[`, "pos"))
  E <- diag(length(p))[, pos, drop = FALSE]
  fq <- function(q) fit$obj$fn(rc$p(q))
  nu <- noise_along(fq, numeric(length(p)), E)
  # the twin's theta, at its optimum, in its own (centered) coordinates
  it <- which(names(fz$opt$par) == "theta")
  Ez <- diag(length(fz$opt$par))[, it, drop = FALSE]
  nz <- noise_along(function(q) fz$obj$fn(q), fz$opt$par, Ez)
  cat("objective noise along centered theta, user tape:",
      signif(nu, 2), "\n")
  cat("objective noise along theta, centered twin tape:",
      signif(nz, 2), "\n")
  g <- fit$obj$gr(p)
  cat("gradient in centered coords (max abs):",
      signif(max(abs(rc$grad(numeric(length(p)), g))), 3),
      "; raw max abs:", signif(max(abs(g)), 3), "\n")
  h <- ns$fit_outer_hessian(fit)
  ev <- eigen((h$Hq + t(h$Hq)) / 2, symmetric = TRUE, only.values = TRUE)$values
  cat("Hq eigen min/max:", signif(min(ev), 3), signif(max(ev), 3),
      "; max |Eq| / max |Hq|:", signif(max(abs(h$Eq)) / max(abs(h$Hq)), 3), "\n")
  th <- fit$estimates$theta
  cat("raw theta:", signif(th, 4), "\n")
  if (length(w)) cat("warnings:", substr(paste(w, collapse = " || "), 1, 300), "\n")
}
