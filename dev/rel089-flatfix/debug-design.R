# rel089 flat fix: why the design read stays flat on shifted designs
# (test-design-offset.R's products at 1e5) and slope-center's fits.
#   Rscript dev/rel089-flatfix/debug-design.R
.libPaths(c("C:/Users/adf44/source/r/rellib-r30",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
q <- function(expr) withCallingHandlers(expr, warning = function(w) invokeRestart("muffleWarning"),
                                       message = function(m) invokeRestart("muffleMessage"))
look <- function(lab, fit) {
  cat("\n==", lab, " np", length(fit$opt$par), " par_units", signif(fit$par_units, 3), "\n")
  p <- fit$opt$par
  pn <- names(p)
  M <- ns$reparam_basis(fit$frame, pn, est = fit$estimates)
  cat(" M NULL:", is.null(M), if (!is.null(M)) c(" pos", attr(M, "pos"), " kappa(M)", signif(kappa(M), 3)), "\n")
  r <- ns$cert_flat_check(fit)
  cat(" check: run", r$run, " ratio", signif(r$ratio, 3), " flat", r$flat, " coords", r$coords, " pars", r$pars, "\n")
  free <- seq_along(p)
  dz <- tryCatch(ns$cert_flat_design(fit, free), error = function(e) conditionMessage(e))
  if (is.list(dz)) {
    rd <- ns$cert_flat_read(dz$H)
    cat(" design read: run", rd$run, " ratio", signif(rd$ratio, 3), " asym", signif(rd$asym, 3), "\n")
    print(signif(diag(dz$H), 4))
    # the same along M from the AD Hessian, for comparison
    if (!length(fit$obj$env$random)) {
      H <- fit$obj$he(p)
      HM <- crossprod(dz$M, H %*% dz$M)
      rm <- ns$cert_flat_read(HM)
      cat(" M' H_ad M: ratio", signif(rm$ratio, 3), " asym", signif(rm$asym, 3), "\n")
    }
  } else cat(" design:", format(dz), "\n")
  rp <- tryCatch(fit$obj$env$.frmtmb_reparam_h, error = function(e) NULL)
  if (!is.null(rp$h$H)) {
    rr <- ns$cert_flat_read(rp$h$H)
    cat(" SE check's kept reparam Hessian: ratio", signif(rr$ratio, 3), " asym", signif(rr$asym, 3), "\n")
  }
}
set.seed(1)
n <- 200
z1 <- stats::rnorm(n); z2 <- stats::rnorm(n)
d <- data.frame(z1, z2, w1 = z1 + 1e5, w2 = z2 + 1e5)
d$y <- 1 + 0.5 * z1 - 0.3 * z2 + 0.4 * z1 * z2 + stats::rnorm(n, 0, 0.5)
look("y ~ w1 * w2 at 1e5", q(frm(bf(y ~ w1 * w2), data = d)))
set.seed(11)
x <- stats::rnorm(100)
d2 <- data.frame(x1 = x, x2 = x + stats::rnorm(100, 0, 1e-2), x3 = x + stats::rnorm(100, 0, 1e-2))
d2$y <- 1 + x + stats::rnorm(100)
look("near-collinear x1 x2 x3", q(frm(y ~ x1 + x2 + x3, data = d2)))
cat("DEBUG DONE\n")
