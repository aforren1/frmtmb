# rel085 key-table copy (lane slopecenter) of dev/slopecenter-g1meas.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - setwd(): frmtmb-wt-slopecenter -> frmtmb-wt-rel085
#   - .libPaths: c(<lib arg>, user lib) (was <lib arg>, rellib-r23, user lib); the queue passes rellib-r24
#   - added one cat("lib: frmtmb <version> from <library>") line (output only)
# ----- original script follows -----
# Lane slopecenter, fix round 4 (G1): marginaleffects on the build, in
# the centered coordinates of interop_centered(), against the twin on the
# standardized column. Per design, spread and seed: whether the centered
# coordinates are used, their cancellation, and per kind of row the SE
# error, NaN and warnings.
# Usage: Rscript dev/slopecenter-g1meas.R <lib> [designs]
setwd("C:/Users/adf44/source/r/frmtmb-wt-rel085")
a <- commandArgs(TRUE)
.libPaths(c(a[1], "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb); library(marginaleffects)})
ns <- asNamespace("frmtmb")
cat("lib:", dirname(find.package("frmtmb")), "\n")
cat("lib: frmtmb", format(packageVersion("frmtmb")), "from", dirname(find.package("frmtmb")), "\n")
mkd <- function(seed, s, ng = 20, yscale = 1, ylev = 0, fam = "gau",
                c0 = 2000) {
  set.seed(seed)
  g <- factor(rep(seq_len(ng), each = 15))
  n <- length(g)
  z <- rnorm(n)
  eta <- 0.5 + rnorm(ng, 0, 0.5)[g] + rnorm(ng, 0, 0.5)[g] * z + 0.3 * z
  y <- if (fam == "pois") rpois(n, exp(eta / 2)) else
    ylev + yscale * (eta + rnorm(n))
  data.frame(g = g, x = c0 + s * z, y = y, z = z)
}
rel <- function(a, b) max(abs(a - b) / abs(b))
pr <- function(f, d, kind) {
  switch(kind,
    insample = predictions(f)$std.error,
    grid = predictions(f, newdata = d)$std.error,
    avg = avg_predictions(f)$std.error,
    avg2 = avg_predictions(f)$std.error,
    cmp = avg_comparisons(f, variables = list(x = "sd"))$std.error,
    grid_cl = predictions(f, newdata = d, vcov = ~ g)$std.error,
    hyp = hypotheses(f, hypothesis = "b2 = 0")$std.error)
}
designs <- list(
  base = list(), y1000 = list(yscale = 1000, ylev = 5000),
  ng100 = list(ng = 100), pois = list(fam = "pois"),
  reml = list(REML = TRUE), age = list(c0 = 40))
if (length(a) > 1) designs <- designs[strsplit(a[2], ",")[[1]]]
for (dn in names(designs)) for (s in c(3, 0.3, 0.1, 0.03, 0.01)) {
  for (seed in c(11, 12)) {
    ds <- designs[[dn]]
    d <- do.call(mkd, c(list(seed = seed, s = if (dn == "age") 10 * s else s),
                        ds[setdiff(names(ds), "REML")]))
    m <- mean(d$x); sx <- sd(d$x)
    dz <- d; dz$x <- (d$x - m) / sx
    fam <- if (identical(ds$fam, "pois")) poisson() else gaussian()
    reml <- isTRUE(ds$REML)
    f <- suppressWarnings(frm(y ~ x + (1 + x | g), data = d, family = fam,
                              REML = reml))
    fz <- suppressWarnings(frm(y ~ x + (1 + x | g), data = dz, family = fam,
                               REML = reml))
    nd <- data.frame(g = d$g[c(1, 16, 31)],
                     x = m + sx * c(-1, 0, 2))
    ndz <- nd; ndz$x <- (nd$x - m) / sx
    ic <- ns$interop_centered(f)
    for (kind in c("insample", "grid", "avg", "avg2", "cmp", "grid_cl",
                   "hyp")) {
      ref <- suppressWarnings(tryCatch(pr(fz, ndz, kind),
                                       error = function(e) NA_real_))
      # a comparison of one sd is one in z; a test of the slope is 1/sx
      if (kind %in% c("cmp", "hyp")) {
        ref <- suppressWarnings(tryCatch(
          if (kind == "cmp") {
            avg_comparisons(fz, variables = list(x = "sd"))$std.error
          } else {
            hypotheses(fz, hypothesis = "b2 = 0")$std.error / sx
          }, error = function(e) NA_real_))
      }
      w <- character(0)
      v <- withCallingHandlers(
        tryCatch(pr(f, nd, kind), error = function(e) {
          w <<- c(w, paste("ERROR", conditionMessage(e))); NA_real_ }),
        warning = function(x) {
          w <<- c(w, class(x)[1]); invokeRestart("muffleWarning") })
      cat(sprintf(paste0("%-6s s %-4g seed %d centered %-5s kappa_u %8.2g",
                         " %-8s | SE rel %.1e NaN %-5s warn %s\n"),
                  dn, s, seed, !is.null(ic),
                  if (is.null(ic)) NA else ic$kappa, kind, rel(v, ref),
                  any(!is.finite(v)), paste(unique(w), collapse = ",")))
    }
  }
}
