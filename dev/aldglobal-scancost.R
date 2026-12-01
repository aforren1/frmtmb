# Lane aldglobal, fix round 1: the cost of the quantile_elf() sawtooth
# scan on the review's designs (dev/reviews/aldglobal-review-elf.R part
# 2: n rows, g1 with n / 10 levels, g2 with 40), measured inside one
# process: the fit's time, then
# elf_laplace_scan() alone on that fit (minimum of 3 calls each), and
# the number of objective evaluations the scan made.
#   Rscript dev/aldglobal-scancost.R
lib_arg <- "lane"
source("dev/aldglobal-common.R")
for (n in c(1000, 5000)) {
  set.seed(31000 + n)
  d <- data.frame(x = stats::rnorm(n),
                  g1 = factor(sample(seq_len(n / 10), n, TRUE)),
                  g2 = factor(sample(seq_len(40), n, TRUE)))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(n / 10, 0, 0.7)[as.integer(d$g1)] +
    stats::rnorm(40, 0, 0.5)[as.integer(d$g2)] + stats::rnorm(n)
  for (fo in list(bf(y ~ x + (1 | g1), quantile = 0.5),
                  bf(y ~ x + (1 | g1) + (1 | g2), quantile = 0.5),
                  bf(y ~ x + (1 + x | g1) + (1 | g2), quantile = 0.5))) {
    for (h in c(0.1, 0.25, 1)) {
      t0 <- proc.time()[["elapsed"]]
      r <- cap(frm(fo, family = quantile_elf(smoothing = h), data = d))
      tf <- proc.time()[["elapsed"]] - t0
      f <- r$v
      cnt <- new.env()
      cnt$n <- 0L
      fn0 <- f$obj$fn
      ts <- numeric(3)
      for (k in 1:3) {
        f$obj$fn <- function(...) {
          cnt$n <- cnt$n + 1L
          fn0(...)
        }
        cnt$n <- 0L
        t1 <- proc.time()[["elapsed"]]
        sc <- ns$elf_laplace_scan(f, f$control, f$cache$bounds)
        ts[k] <- proc.time()[["elapsed"]] - t1
      }
      f$obj$fn <- fn0
      cat(sprintf(paste0("n %d %-34s h %.2f fit %.2f s | scan ",
                         "min %.2f s, %d evaluations | warned %s | %s\n"),
                  n, deparse(fo$formula), h, tf, min(ts), cnt$n,
                  !is.null(sc), paste(unique(sub("^frmtmb_", "", r$wc)),
                                      collapse = ",")))
    }
  }
}
cat("DONE\n")
