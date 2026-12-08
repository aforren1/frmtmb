# Lane aldglobal2, item 1: does the quantile model's search hold on every
# rounding? y * (1 + 2e-15 k), k = 0 to 20, on design E seeds given;
# each fit must be proved global with code 0 and only the refusal of the
# standard error, and its logLik must agree across roundings to the
# search's tolerance (2e-5 absolute, far above the 1e-13 the rounding
# moves the data).
#   Rscript dev/aldglobal2-ulps.R <base|lane> <seeds> [n]
a <- commandArgs(TRUE)
lib_arg <- a[1]
seeds <- eval(parse(text = a[2]))
n <- if (length(a) >= 3) as.integer(a[3]) else 200L
source("dev/aldglobal2-common.R")
for (s in seeds) {
  d0 <- make_E(s, n)
  lls <- numeric(0)
  ok <- 0L
  bad <- character(0)
  for (k in 0:20) {
    d <- d0
    d$y <- d0$y * (1 + 2e-15 * k)
    r <- cap(frm(bf(y ~ x, quantile ~ z), family = asym_laplace(), data = d))
    f <- r$v
    good <- !inherits(f, "error") && identical(f$opt$convergence, 0L) &&
      isTRUE(f$opt$ald_cert$global) &&
      identical(unique(r$wc), "frmtmb_ald_no_se")
    if (good) ok <- ok + 1L else bad <- c(bad, paste0(k, ":", paste(unique(r$wc),
                                                                   collapse = "+")))
    if (!inherits(f, "error")) lls <- c(lls, as.numeric(logLik(f)))
  }
  cat(sprintf("E %d n %d: proved global %d of 21 | logLik range %.3e (min %.8f) %s\n",
              s, n, ok, diff(range(lls)), min(lls), paste(bad, collapse = " ")))
}
cat("DONE\n")
