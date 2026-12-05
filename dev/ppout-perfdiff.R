# Lane ppout, fix round 1: the outputs of dev/ppout-perf.R before and
# after the doubles paths, to show they hold their values.
WT <- "C:/Users/adf44/source/r/frmtmb-wt-ppout/dev/ppout-out"
a <- readRDS(file.path(WT, "perf-before.rds"))
b <- readRDS(file.path(WT, "perf-after.rds"))
for (nm in intersect(names(a), names(b))) {
  x <- as.numeric(a[[nm]])
  y <- as.numeric(b[[nm]])
  fin <- is.finite(x) & is.finite(y)
  same_nf <- identical(is.finite(x), is.finite(y))
  rel <- if (any(fin)) max(abs(x[fin] - y[fin]) / pmax(abs(x[fin]), 1e-300)) else NA
  cat(sprintf("DIFF %-24s cells=%d identical=%s nonfinite_same=%s maxrel=%.3e differing=%d\n",
              nm, length(x), identical(x, y), same_nf, rel,
              sum(x != y, na.rm = TRUE)))
}
