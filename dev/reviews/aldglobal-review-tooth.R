# Review of lane aldglobal, item 8: the sawtooth test requires the fit to
# stop on a tooth at every rounding. Does it, on larger perturbations of
# the same data (still the same data to 1e-12), and are the stops that
# do not warn at the highest point of the check's own scan?
#   Rscript dev/reviews/aldglobal-review-tooth.R lane
lib_arg <- "lane"
source("dev/reviews/aldglobal-review-common.R")
set.seed(20261123)
n <- 80
d <- data.frame(x = stats::rnorm(n), g = factor(rep(seq_len(n / 4), each = 4)))
u <- stats::rnorm(n / 4, 0, 0.7)[as.integer(d$g)]
y0 <- 1 + 0.5 * d$x + u + stats::rnorm(n)
fo <- bf(y ~ x + (1 | g), quantile = 0.9)
tab <- NULL
for (eps in c(2e-15, 1e-13, 1e-11)) for (k in 1:15) {
  d$y <- y0 * (1 + eps * k)
  r <- cap(frm(fo, family = quantile_elf(smoothing = 0.25), data = d))
  f <- r$v
  saw <- "frmtmb_laplace_sawtooth" %in% r$wc
  cat(sprintf("eps %.0e k %2d code %d ll %.6f theta %.4f sawtooth %-5s | %s\n",
              eps, k, f$opt$convergence, as.numeric(logLik(f)),
              f$opt$par[names(f$opt$par) == "theta"][1], saw,
              paste(unique(r$wc), collapse = ",")))
  tab <- rbind(tab, data.frame(eps = eps, saw = saw,
                               ll = as.numeric(logLik(f))))
}
for (e in split(tab, tab$eps)) {
  cat(sprintf("SUMMARY eps %.0e: warned %d of %d | ll range %.3e\n",
              e$eps[1], sum(e$saw), nrow(e), diff(range(e$ll))))
}
cat("DONE\n")
