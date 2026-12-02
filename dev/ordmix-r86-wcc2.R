# Lane ordmix: why weights 1/500 on cum_cum seed 3 (dev/ordmix-r86-wcc.R)
# still end 6.5e-5 per unit below weights 1 on the lane build: the opt
# records of both fits side by side.
#   Rscript dev/ordmix-r86-wcc2.R <arm>
args <- commandArgs(trailingOnly = TRUE)
libs <- c("C:/Users/adf44/source/r/rellib-r23",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (args[1] == "lane") libs <- c("C:/Users/adf44/source/r/wt-ordmix-lib", libs)
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), "\n")
wdata <- function(seed, n, w) {
  set.seed(seed)
  x <- rnorm(n)
  cls <- rbinom(n, 1, 0.4)
  lat <- ifelse(cls == 1, 1.5 * x + 1, -0.8 * x - 1) + rlogis(n)
  data.frame(x = x, y = 1L + (lat > -1.5) + (lat > 0) + (lat > 1.5), w = w)
}
q <- function(e) suppressWarnings(suppressMessages(e))
fs <- lapply(c(1, 1 / 500), function(wv) {
  q(frm(bf(y | weights(w) ~ x), family = mixture(cumulative(), cumulative()),
        data = wdata(3, 500, wv), control = frmtmb_control(starts = 0),
        verbose = TRUE))
})
for (i in 1:2) {
  o <- fs[[i]]$opt
  cat("\nfit", i, ": objective", o$objective, "conv", o$convergence,
      o$message, "iters", o$iterations, "evals", o$evals, "\n")
  cat("fields:", paste(names(o), collapse = " "), "\n")
  print(signif(o$par, 8))
}
cat("\nobjective of fit 2 at fit 1's par, per unit:",
    fs[[2]]$obj$fn(fs[[1]]$opt$par) * 500, "\n")
cat("max |grad| per unit at each: ",
    max(abs(fs[[1]]$obj$gr(fs[[1]]$opt$par))),
    max(abs(fs[[2]]$obj$gr(fs[[2]]$opt$par))) * 500, "\n")
