# rel085 key-table copy (lane slopecenter) of dev/reviews/slopecenter-rr3-mfx.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - setwd(): frmtmb-wt-slopecenter -> frmtmb-wt-rel085
#   - .libPaths: c(rellib-r24, user lib) (was wt-slopecenter-lib, rellib-r23, user lib)
#   - added one cat("lib: frmtmb <version> from <library>") line (output only)
# ----- original script follows -----
# Third re-review of lane slopecenter (fix round 3, F1/F2): is the gate
# centered_mfx_refused() (kappa > 1e9) a proof? For each design, the
# predictions() SE with the gate as built and with the gate switched off
# in this session only (nothing on disk changes), against the twin on
# the standardized column. Designs vary what the calibration
# "3e-9 sqrt(kappa)" was measured on: the response's scale and level,
# the number of groups, and the rows (in-sample, a datagrid, an average).
setwd("C:/Users/adf44/source/r/frmtmb-wt-rel085")
.libPaths(c("C:/Users/adf44/source/r/rellib-r24",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb); library(marginaleffects)})
ns <- asNamespace("frmtmb")
cat("lib:", find.package("frmtmb"), "\n")
cat("lib: frmtmb", format(packageVersion("frmtmb")), "from", dirname(find.package("frmtmb")), "\n")
mkd <- function(seed, s, ng = 20, yscale = 1, ylev = 0) {
  set.seed(seed)
  g <- factor(rep(seq_len(ng), each = 15))
  n <- length(g)
  z <- rnorm(n)
  eta <- 0.5 + rnorm(ng, 0, 0.5)[g] + rnorm(ng, 0, 0.5)[g] * z + 0.3 * z
  data.frame(g = g, x = 2000 + s * z, y = ylev + yscale * (eta + rnorm(n)))
}
rel <- function(a, b) max(abs(a - b) / abs(b))
swap <- function(name, value) {
  old <- get(name, envir = ns)
  unlockBinding(name, ns); assign(name, value, envir = ns); lockBinding(name, ns)
  old
}
pr <- function(f, d, kind) {
  switch(kind,
    insample = predictions(f)$std.error,
    grid = predictions(f, newdata = d)$std.error,
    avg = avg_predictions(f)$std.error)
}
designs <- list(
  base = list(),
  y1000 = list(yscale = 1000, ylev = 5000),
  ng100 = list(ng = 100))
for (dn in names(designs)) for (s in c(0.3, 0.1, 0.03)) for (seed in c(11, 12)) {
  d <- do.call(mkd, c(list(seed = seed, s = s), designs[[dn]]))
  m <- mean(d$x); sx <- sd(d$x)
  dz <- d; dz$x <- (d$x - m) / sx
  f <- frm(y ~ x + (1 + x | g), data = d)
  fz <- frm(y ~ x + (1 + x | g), data = dz)
  nd <- data.frame(g = d$g[c(1, 16, 31)], x = 2000 + s * c(-1, 0, 2))
  ndz <- nd; ndz$x <- (nd$x - m) / sx
  kap <- ns$centered_cancellation(f)
  for (kind in c("insample", "grid", "avg")) {
    w <- character(0)
    built <- withCallingHandlers(
      tryCatch(pr(f, nd, kind), error = function(e) NA_real_),
      warning = function(c) { w <<- c(w, conditionMessage(c))
                              invokeRestart("muffleWarning") })
    old <- swap("centered_mfx_refused", function(fit) FALSE)
    off <- suppressWarnings(tryCatch(pr(f, nd, kind), error = function(e) NA_real_))
    swap("centered_mfx_refused", old)
    ref <- suppressWarnings(pr(fz, ndz, kind))
    cat(sprintf("%-6s s %-4g seed %d kappa %.1e %-8s | built: NaN %s warn %d | gate off: SE rel %.1e\n",
                dn, s, seed, kap, kind, any(!is.finite(built)), length(w),
                rel(off, ref)))
  }
}
