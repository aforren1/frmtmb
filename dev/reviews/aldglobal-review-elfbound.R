# Review of lane aldglobal: every warning of a quantile_elf() fit held by
# a bound on its group sd, lane and base.
#   Rscript dev/reviews/aldglobal-review-elfbound.R <lane|base>
lib_arg <- commandArgs(TRUE)[1]
source("dev/reviews/aldglobal-review-common.R")
set.seed(20261114)
n <- 80
d <- data.frame(x = stats::rnorm(n), g = factor(rep(seq_len(n / 4), each = 4)))
d$y <- 1 + 0.5 * d$x + stats::rnorm(n / 4, 0, 1.5)[as.integer(d$g)] +
  stats::rnorm(n)
fo <- bf(y ~ x + (1 | g), quantile = 0.5)
r <- cap(frm(fo, family = quantile_elf(smoothing = 1), data = d,
             prior = set_prior("", class = "sd", ub = 0.85)))
cat("code", r$v$opt$convergence, "ll", as.numeric(logLik(r$v)), "\n")
for (k in seq_along(r$wc)) {
  cat(r$wc[k], ":", substr(gsub("[[:space:]]+", " ", r$wm[k]), 1, 600), "\n")
}
cat("DONE\n")
