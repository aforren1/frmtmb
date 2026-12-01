# Lane gratia: gratia 0.12.1's automatic derivative step, its code and
# its second derivative on the fixture of test-curve-gratia.R, against
# mgcv's own lpmatrix stencil at frmtmb's step and at 1e-7.
# Usage: Rscript dev/gratia-eps.R <gratia-lib or "user">
args <- commandArgs(TRUE)
user <- "C:/Users/adf44/AppData/Local/R/win-library/4.6"
.libPaths(c(if (args[1] != "user") args[1],
            "C:/Users/adf44/source/r/rellib-r23", user))
suppressPackageStartupMessages(library(mgcv))
cat("lib: gratia", format(packageVersion("gratia")),
    dirname(find.package("gratia")), "\n")
ns <- asNamespace("gratia")
nm <- ls(ns, all.names = TRUE)
h <- nm[grepl("eps", nm, ignore.case = TRUE)]
cat("names:", h, "\n")
for (f in h) if (is.function(ns[[f]])) {
  cat("#### ", f, "\n")
  print(ns[[f]])
}

set.seed(7)
d <- data.frame(x = sort(stats::runif(300)))
d$y <- 2 * sin(pi * d$x) + 0.6 * d$x + stats::rnorm(300, 0, 0.4)
gm <- mgcv::gam(y ~ s(x, k = 10), data = d, method = "ML")
g <- data.frame(x = seq(0.05, 0.95, length.out = 25))
stencil <- function(e) {
  gl <- g; gl$x <- g$x - e
  gh <- g; gh$x <- g$x + e
  (mgcv::predict.gam(gm, newdata = gh, type = "lpmatrix") -
     2 * mgcv::predict.gam(gm, newdata = g, type = "lpmatrix") +
     mgcv::predict.gam(gm, newdata = gl, type = "lpmatrix")) / e^2
}
ref <- as.numeric(stencil(1e-4 * diff(range(g$x))) %*% stats::coef(gm))
for (e in list(NULL, 1e-7)) {
  gd <- gratia::derivatives(gm, select = "s(x)", data = g, order = 2,
                            type = "central", eps = e)
  cat(sprintf("D2 eps=%s max_abs_err=%.4g rel_to_scale=%.4g\n",
              if (is.null(e)) "default" else format(e),
              max(abs(gd$.derivative - ref)),
              max(abs(gd$.derivative - ref)) / max(abs(ref))))
}
