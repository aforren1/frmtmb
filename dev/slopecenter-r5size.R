# Lane slopecenter, fix round 2, R5: the size of a route-(b) fit (item
# 5074's year, seed 2) against autoscale = FALSE, fresh and after its
# standard errors were read, and what its cache holds.
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
src <- readLines("tests/testthat/test-slope-center.R")
eval(parse(text = src[seq_len(grep("^conditions_of", src) - 1L)]))
d <- year_data(2, 3)
sz <- function(x) {
  f <- tempfile(fileext = ".rds")
  saveRDS(x, f)
  on.exit(unlink(f))
  file.size(f)
}
q <- function(expr) suppressWarnings(suppressMessages(expr))
f <- q(frm(y ~ 1 + (1 + x | g), data = d))
fa <- q(frm(y ~ 1 + (1 + x | g), data = d,
            control = frmtmb_control(autoscale = FALSE)))
cat("route b:", !is.null(f$opt$prefit_point), "\n")
cat("fresh: object.size", format(object.size(f), units = "MB"), "vs",
    format(object.size(fa), units = "MB"), "; RDS", sz(f), "vs", sz(fa),
    "bytes; prefit_point", sz(f$opt$prefit_point), "bytes\n")
cat("cache after the fit:", paste(sort(ls(f$cache)), collapse = " "), "\n")
q(fitted(f)); q(fitted(fa)); q(ranef(f, condVar = TRUE))
q(ranef(fa, condVar = TRUE))
cat("after fitted() and ranef(): RDS", sz(f), "vs", sz(fa), "bytes\n")
cat("cache:", paste(sort(ls(f$cache)), collapse = " "), "\n")
for (nm in sort(ls(f$cache))) {
  cat(sprintf("  %-22s %9d bytes\n", nm, sz(get(nm, envir = f$cache))))
}
