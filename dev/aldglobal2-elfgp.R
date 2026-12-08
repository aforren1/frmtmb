# Lane aldglobal2, item 5 (backlog 6791): the gp() start reads the
# response for the families R/gp-start.R lists. quantile_elf(smoothing =
# 1) with y ~ x + gp(z), 60 rows, seeds 1 to 6: logLik, code, warnings
# and time, base against lane.
#   Rscript dev/aldglobal2-elfgp.R <base|lane>
lib_arg <- commandArgs(TRUE)[1]
source("dev/aldglobal2-common.R")
n <- 60
for (s in 1:6) {
  set.seed(20261205 + s)
  d <- data.frame(x = rnorm(n), z = runif(n))
  d$y <- 1 + 0.5 * d$x + sin(4 * d$z) + rnorm(n, 0, 0.5)
  t0 <- proc.time()
  r <- cap(frm(bf(y ~ x + gp(z), quantile = 0.5),
               family = quantile_elf(smoothing = 1), data = d))
  tt <- proc.time() - t0
  f <- r$v
  cat(sprintf("seed %d: ll %.6f code %s elapsed %.2f | %s\n", s,
              if (inherits(f, "error")) NA else as.numeric(logLik(f)),
              if (inherits(f, "error")) "ERR" else f$opt$convergence,
              tt[["elapsed"]],
              paste(unique(sub("^frmtmb_", "", r$wc)), collapse = ",")))
}
cat("DONE\n")
