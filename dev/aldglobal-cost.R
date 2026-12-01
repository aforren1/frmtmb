# Lane aldglobal: what the search costs. Designs D (sigma ~ z, quantile
# estimated) and F2 (sigma ~ z, quantile 0.2) of
# dev/aldglobal-multistart.R at n rows; the fit's elapsed time, the
# search's linear programs, and the result.
#   Rscript dev/aldglobal-cost.R <base|lane> <n values> <seeds>
a <- commandArgs(TRUE)
lib_arg <- a[1]
ns_ <- eval(parse(text = a[2]))
seeds <- eval(parse(text = a[3]))
source("dev/aldglobal-common.R")
for (n in ns_) for (des in c("F2", "D")) for (s in seeds) {
  set.seed(4000 + s)
  d <- data.frame(x = rnorm(n), z = rnorm(n))
  d$y <- 1 + 0.5 * d$x + exp(0.4 * d$z) * rnorm(n)
  fo <- if (des == "D") bf(y ~ x, sigma ~ z) else
    bf(y ~ x, sigma ~ z, quantile = 0.2)
  # warm the tape builder once so the timing reads the fit
  if (s == seeds[1]) invisible(cap(frm(fo, family = asym_laplace(), data = d)))
  tm <- numeric(3)
  for (k in 1:3) {
    t0 <- proc.time()[["elapsed"]]
    r <- cap(frm(fo, family = asym_laplace(), data = d))
    tm[k] <- proc.time()[["elapsed"]] - t0
  }
  f <- r$v
  cert <- f$opt$ald_cert
  ev <- cert$search$evals %||% NA
  cat(sprintf("%s n %5d seed %d | time min %.2f max %.2f | evals %s | global %s | ll %.6f | %s\n",
              des, n, s, min(tm), max(tm), format(ev), isTRUE(cert$global),
              as.numeric(logLik(f)),
              paste(unique(sub("^frmtmb_", "", r$wc)), collapse = ",")))
}
cat("DONE\n")
