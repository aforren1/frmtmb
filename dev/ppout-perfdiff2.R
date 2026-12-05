# Lane ppout, fix round 2: the installed outputs of fix round 1 against
# fix round 2 (the count PIT by d-function, the named-tail quantile).
WT <- "C:/Users/adf44/source/r/frmtmb-wt-ppout/dev/ppout-out"
a <- readRDS(file.path(WT, "perf-installed-fix1.rds"))
b <- readRDS(file.path(WT, "perf-installed.rds"))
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
