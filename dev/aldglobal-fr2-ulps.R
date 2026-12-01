# Lane aldglobal, fix round 2: does the "no maximum" verdict of item S1
# hold on every rounding of the data? The test's four cases (the short
# review's tinyE seeds 23 and 24 with sigma ~ z, 7 and 17 with a constant
# sigma) and its absent case (seed 2), y * (1 + 2e-15 k), k = 0..20.
#   Rscript dev/aldglobal-fr2-ulps.R
lib_arg <- "lane"
source("dev/aldglobal-common.R")
mk <- function(s) {
  set.seed(7000 + s)
  x <- rnorm(9)
  z <- rnorm(9)
  sdv <- exp(1.2 * z / max(1, sd(z)))
  data.frame(x = x, z = z, y = 1 + 0.5 * x + sdv * rnorm(9))
}
cases <- list(list(fo = bf(y ~ x, sigma ~ z), s = 23, want = "nomax"),
              list(fo = bf(y ~ x, sigma ~ z), s = 24, want = "nomax"),
              list(fo = bf(y ~ x), s = 7, want = "nomax"),
              list(fo = bf(y ~ x), s = 17, want = "nomax"),
              list(fo = bf(y ~ x, sigma ~ z), s = 2, want = "global"),
              list(fo = bf(y ~ x), s = 2, want = "global"))
for (cs in cases) {
  d0 <- mk(cs$s)
  ok <- 0L
  for (k in 0:20) {
    d <- d0
    d$y <- d0$y * (1 + 2e-15 * k)
    r <- cap(frm(cs$fo, family = asym_laplace(), data = d))
    got <- if (isTRUE(r$v$opt$ald_cert$global)) "global" else
      if (any(grepl("the likelihood has no maximum: it still rises", r$w,
                    fixed = TRUE))) "nomax" else "other"
    ok <- ok + (got == cs$want)
  }
  cat(sprintf("%-22s seed %2d want %-6s: %d of 21\n",
              deparse(cs$fo$formula), cs$s, cs$want, ok))
}
cat("DONE\n")
