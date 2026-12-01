# Lane slopecenter: the noise of the Hessian along the centered
# coordinates, against the inner solver's tolerance.
# Usage: Rscript dev/slopecenter-dbg6.R <design> <seed>
a <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
source("dev/slopecenter-designs.R")
ds <- designs[[a[1]]]
d <- ds$data(as.integer(a[2]))
f <- suppressWarnings(suppressMessages(frm(ds$form, data = d,
                                           family = ds$family)))
p <- f$opt$par
np <- length(p)
U <- ns$outer_re_basis(f)
rc <- ns$outer_re_coords(U, p)
str(f$obj$env$inner.control)
one <- function(lab) {
  h <- ns$fd_hessian(stats::setNames(numeric(np), names(p)),
                     function(q) rc$grad(q, as.numeric(f$obj$gr(rc$p(q)))),
                     eps = 1e-3)
  cat(lab, "diag Hq:", signif(diag(h$H), 3), "\n")
  cat(lab, "row max E/diag:", signif(apply(h$E, 1, max) / abs(diag(h$H)), 3),
      "\n")
}
one("default")
g0 <- as.numeric(f$obj$gr(p))
g1 <- as.numeric(f$obj$gr(p))
cat("grad repeat diff:", signif(g1 - g0, 3), "\n")
ic <- f$obj$env$inner.control
for (tl in c(1e-10, 1e-12)) {
  f$obj$env$inner.control$tol <- tl
  f$obj$env$inner.control$tol10 <- 0
  one(paste("tol", tl))
}
f$obj$env$inner.control <- ic
