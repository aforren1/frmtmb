# Reviewer of lane aldglobal2: quantile_elf() with two nested grouping
# factors at 2000 rows, the default call (no quadrature, no control).
# The lane routes it to nested quadrature, whose guard predicts 6 GB.
#   Rscript dev/reviews/aldglobal2-rv-nest2000.R <base|lane> [n]
a <- commandArgs(TRUE)
lib_arg <- a[1]
n <- if (length(a) >= 2) as.integer(a[2]) else 2000L
setwd("C:/Users/adf44/source/r/frmtmb-wt-aldglobal2")
source("dev/aldglobal2-common.R")
set.seed(20261210)
G <- n / 10
d <- data.frame(x = rnorm(n), g = factor(rep(seq_len(G), each = 10)),
                k = factor(rep(1:2, length.out = n)))
d$y <- 1 + 0.5 * d$x + rnorm(G, 0, 0.7)[d$g] + rnorm(n)
t0 <- proc.time()
r <- cap(frm(bf(y ~ x + (1 | g / k), quantile = 0.5), family = quantile_elf(),
             data = d))
tt <- (proc.time() - t0)[["elapsed"]]
f <- r$v
if (inherits(f, "error")) {
  cat(sprintf("NEST %s n %d | %.1f s | ERROR: %s\n", lib_arg, n, tt,
              gsub("\\s+", " ", conditionMessage(f))))
} else {
  cat(sprintf("NEST %s n %d | %.1f s | ll %.8f | code %d | quad %s | warn %s\n",
              lib_arg, n, tt, as.numeric(logLik(f)), f$opt$convergence,
              isTRUE(f$quadrature),
              paste(unique(sub("^frmtmb_", "", r$wc)), collapse = ",")))
}
cat("DONE\n")
