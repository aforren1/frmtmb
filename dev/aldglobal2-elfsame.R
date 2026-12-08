# Lane aldglobal2, item 4: where the quadrature route does not apply, a
# quantile_elf() fit is unchanged. Fixed effects only (y ~ x), a crossed
# pair (1 | g) + (1 | h), and (1 | g) with quadrature = FALSE, on the
# earlier count's g4 design, seeds 20261114 to 20261118, smoothing 0.25
# and 1; the logLik and estimates printed in full, to compare two builds.
#   Rscript dev/aldglobal2-elfsame.R <base|lane>
lib_arg <- commandArgs(TRUE)[1]
source("dev/aldglobal2-common.R")
for (s in 1:5) for (h in c(0.25, 1)) {
  set.seed(20261113 + s)
  n <- 80
  d <- data.frame(x = rnorm(n), g = factor(rep(1:20, each = 4)),
                  hh = factor(rep(1:8, length.out = n)))
  d$y <- 1 + 0.5 * d$x + rnorm(20, 0, 0.7)[as.integer(d$g)] + rnorm(n)
  fos <- list(fixed = bf(y ~ x, quantile = 0.5),
              crossed = bf(y ~ x + (1 | g) + (1 | hh), quantile = 0.5),
              laplace = bf(y ~ x + (1 | g), quantile = 0.5))
  for (nm in names(fos)) {
    r <- cap(if (nm == "laplace") {
      frm(fos[[nm]], family = quantile_elf(smoothing = h), data = d,
          quadrature = FALSE)
    } else frm(fos[[nm]], family = quantile_elf(smoothing = h), data = d))
    f <- r$v
    cat(sprintf("seed %d h %.2f %-7s quad %s code %d ll %.17g | %s\n", s, h,
                nm, isTRUE(f$quadrature), f$opt$convergence,
                as.numeric(logLik(f)),
                paste(unique(sub("^frmtmb_", "", r$wc)), collapse = ",")))
    cat("  par:", sprintf("%.17g", f$opt$par), "\n")
  }
}
cat("DONE\n")
