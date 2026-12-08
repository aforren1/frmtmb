# Lane aldglobal2, item 5: the warnings of the quantile_elf() fits of
# dev/aldglobal2-elfunits.R at y * 1e3 (seed 1, quantile 0.5 and 0.9).
lib_arg <- commandArgs(TRUE)[1]
source("dev/aldglobal2-common.R")
n <- 100
for (s in 1:3) for (qq in c(0.5, 0.9)) {
  set.seed(20261205 + s)
  d <- data.frame(x = rnorm(n), g = factor(rep(1:20, each = 5)))
  d$y <- 1e3 * (1 + 0.5 * d$x + rnorm(20, 0, 0.7)[as.integer(d$g)] + rnorm(n))
  r <- cap(frm(bf(y ~ x + (1 | g), quantile = qq),
               family = quantile_elf(smoothing = 1), data = d))
  cat(sprintf("seed %d q %.1f: %s\n", s, qq,
              paste(unique(substr(r$w, 1, 150)), collapse = " || ")))
}
