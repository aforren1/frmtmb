# Lane sedrop: copy of dev/sedrop-rev-weak.R (the review's scale scan), with
# the named separation coefficients added. A weak proper prior on the
# separating slope.
# The penalized objective has a maximum, but far out, where the
# likelihood's curvature is at rounding. Scale scan, 5 ulp draws each.
#   Rscript dev/sedrop-weak.R lane|base
arm <- commandArgs(TRUE)[1]
libs <- c("C:/Users/adf44/source/r/rellib-r29",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (identical(arm, "lane")) libs <- c("C:/Users/adf44/source/r/wt-sedrop-lib", libs)
.libPaths(libs)
suppressMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
`%||%` <- function(a, b) if (is.null(a)) b else a
grab <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, class(x)[1L]); invokeRestart("muffleWarning")
  }, message = function(x) invokeRestart("muffleMessage"))
  list(value = v, w = w)
}
ref_fit <- function(X, y, lpd1, lpd2, lo, hi) {
  inner <- function(b1) {
    uniroot(function(b0) sum(y - plogis(b0 + b1 * X)), c(-500, 500),
            tol = 1e-13)$root
  }
  pg <- function(b1) {
    b0 <- inner(b1)
    sum((y - plogis(b0 + b1 * X)) * X) + lpd1(b1)
  }
  b1 <- uniroot(pg, c(lo, hi), tol = 1e-12)$root
  b0 <- inner(b1)
  eta <- b0 + b1 * X
  w <- plogis(eta) * plogis(-eta)
  Xm <- cbind(1, X)
  H <- crossprod(Xm, Xm * w) + diag(c(0, -lpd2(b1)))
  list(est = c(b0, b1), se = sqrt(diag(solve(H))))
}
set.seed(801)
x0 <- runif(100, 0, 4)
rows <- list()
for (s in c(1e3, 1e4, 1e5, 1e6, 1e7, 1e8)) {
  for (k in 0:4) {
    d <- data.frame(y = as.integer(x0 > 2), z = (x0 - 2) * (1 + 2e-15 * k))
    r <- grab(frm(bf(y ~ z), data = d, family = bernoulli(),
                  prior = set_prior(sprintf("normal(0, %g)", s), class = "b")))
    f <- r$value
    fe <- fixef(f)
    ref <- ref_fit(d$z, d$y, function(b) -b / s^2, function(b) -1 / s^2, 0, 1e5)
    an <- f$cache$se_fit_an %||% f$cache$se_analysis
    rows[[length(rows) + 1L]] <- data.frame(
      scale = s, k = k, conv = f$opt$convergence,
      est_z = signif(fe[2, "Estimate"], 5), ref_z = signif(ref$est[2], 5),
      se_int = signif(fe[1, "Est.Error"], 4), ref_se_int = signif(ref$se[1], 4),
      se_z = signif(fe[2, "Est.Error"], 4), ref_se_z = signif(ref$se[2], 4),
      rel_int = signif(fe[1, "Est.Error"] / ref$se[1] - 1, 3),
      lost = paste(names(an$lost), an$lost, sep = ":", collapse = " "),
      warn = paste(r$w, collapse = ";"),
      named = paste(f$cache$se_sep_named, collapse = " "))
  }
}
out <- do.call(rbind, rows)
print(out, row.names = FALSE)
cat("WEAK DONE\n")
