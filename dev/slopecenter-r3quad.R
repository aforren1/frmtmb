# Lane slopecenter, fix round 3: the quadratic in a year (seeds 7 to 9):
# the centered tape's Hessian at the fit's point against the user-tape
# route, and the gradients there.
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
setwd("C:/Users/adf44/source/r/frmtmb-wt-slopecenter")
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
src <- readLines("tests/testthat/test-slope-center.R")
eval(parse(text = src[seq_len(grep("^conditions_of", src) - 1L)]))
fo <- y ~ x + I(x^2) + (1 + x | g)
for (seed in 7:9) {
  d <- year_data(seed, 3)
  f <- suppressWarnings(suppressMessages(frm(fo, data = d)))
  ct <- ns$centered_tape(f)
  cat("seed", seed, "autoscaled", f$autoscaled, "ct", !is.null(ct), "\n")
  if (is.null(ct)) next
  gc <- as.numeric(ct$obj$gr(ct$pc))
  gu <- as.numeric(f$obj$gr(f$opt$par))
  cat("  centered gradient", signif(gc, 2), "\n  user gradient", signif(gu, 2), "\n")
  cat("  pc", signif(ct$pc, 4), "\n")
  h <- ns$prefit_outer_hessian(f, ns$outer_re_basis(f))
  cat("  centered Hq diag", signif(diag(h$Hq), 3), "\n  eigen", signif(eigen(h$Hq, symmetric = TRUE, only.values = TRUE)$values, 3), "\n")
  # the pre-fit's own optimum
  cat("  fn at pc", ct$obj$fn(ct$pc), " user fn", f$opt$objective, "\n")
}
cat("normalized condition of the centered Hq\n")
nk <- function(f) {
  h <- ns$prefit_outer_hessian(f, ns$outer_re_basis(f))
  D <- sqrt(abs(diag(h$Hq)))
  e <- eigen(h$Hq / outer(D, D), symmetric = TRUE, only.values = TRUE)$values
  c(min = min(e), max = max(e), ratio = min(e) / max(e))
}
for (seed in 7:9) {
  f <- suppressWarnings(suppressMessages(frm(fo, data = year_data(seed, 3))))
  cat("quad seed", seed, signif(nk(f), 3), "\n")
}
for (s in c(3, 1, 0.3, 0.1, 0.03)) for (seed in 11:12) {
  f <- suppressWarnings(suppressMessages(frm(y ~ x + (1 + x | g),
    data = year_data(seed, s), control = frmtmb_control(autoscale = FALSE))))
  cat("year F s", s, "seed", seed, signif(nk(f), 3), "\n")
}
