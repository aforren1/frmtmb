# Lane aldglobal2, item 4: the quadrature route on every rounding. The
# tooth data (80 rows in groups of 4, quantile 0.9, seed 20261123) and
# design g2 seed 20261114, y * (1 + 2e-15 k), k = 0 to 20, at smoothing
# 0.1 and 0.25: the route taken, code, warnings, and the spread of
# logLik and log sd across roundings.
#   Rscript dev/aldglobal2-elfulps.R <base|lane>
lib_arg <- commandArgs(TRUE)[1]
source("dev/aldglobal2-common.R")
mk <- function(seed, gs, n = 80) {
  set.seed(seed)
  d <- data.frame(x = rnorm(n), g = factor(rep(seq_len(n / gs), each = gs)))
  d$y <- 1 + 0.5 * d$x + rnorm(n / gs, 0, 0.7)[as.integer(d$g)] + rnorm(n)
  d
}
cases <- list(list(seed = 20261123, gs = 4, q = 0.9),
              list(seed = 20261114, gs = 2, q = 0.5))
for (cs in cases) for (h in c(0.1, 0.25)) {
  d0 <- mk(cs$seed, cs$gs)
  lls <- lsd <- numeric(0)
  quad <- 0L
  ok <- 0L
  wc <- character(0)
  for (k in 0:20) {
    d <- d0
    d$y <- d0$y * (1 + 2e-15 * k)
    r <- cap(frm(bf(y ~ x + (1 | g), quantile = cs$q),
                 family = quantile_elf(smoothing = h), data = d))
    f <- r$v
    if (inherits(f, "error")) { wc <- c(wc, "ERROR"); next }
    quad <- quad + isTRUE(f$quadrature)
    ok <- ok + (identical(f$opt$convergence, 0L) && !length(r$wc))
    wc <- c(wc, r$wc)
    lls <- c(lls, as.numeric(logLik(f)))
    lsd <- c(lsd, f$opt$par[[which(names(f$opt$par) == "theta")[1L]]])
  }
  cat(sprintf(paste0("seed %d groups of %d q %.1f smoothing %.2f: quadrature ",
                     "%d of 21 | code 0 and silent %d of 21 | logLik range ",
                     "%.3e | log sd range %.3e | %s\n"),
              cs$seed, cs$gs, cs$q, h, quad, ok, diff(range(lls)),
              diff(range(lsd)), paste(unique(wc), collapse = ",")))
}
cat("DONE\n")
