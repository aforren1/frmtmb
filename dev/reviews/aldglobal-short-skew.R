# Short review of aldglobal fix round 1: the skewR and skewL designs of
# aldglobal-short-coarse.R fail the local proof (code 1, conv_code and
# conv_gradient), 0.14 to 0.25 below the reference. Why, and on base?
#   Rscript dev/reviews/aldglobal-short-skew.R <lane|base>
lib_arg <- commandArgs(TRUE)[1]
source("dev/reviews/aldglobal-review-common.R")
for (des in c("skewR", "skewL")) for (s in 1:3) {
  set.seed(8800 + s)
  n <- 200
  x <- stats::rnorm(n); z <- stats::rnorm(n)
  e <- if (des == "skewR") stats::rexp(n)^2 else -stats::rexp(n)^2
  d <- data.frame(x = x, z = z, y = 1 + 0.5 * x + exp(0.6 * z) * e)
  r <- cap(frm(bf(y ~ x, sigma ~ z), family = asym_laplace(), data = d))
  f <- r$v
  ce <- f$opt$ald_cert
  q <- frmtmb:::eval_dpars(f)[[1L]]$quantile[1L]
  cat(sprintf("%s s%d code %d ok %s global %s quantile %.3g ll %.6f | why: %s | local: %s\n",
              des, s, f$opt$convergence, isTRUE(ce$ok), isTRUE(ce$global), q,
              as.numeric(logLik(f)), ce$why %||% "", ce$local %||% ""))
}
cat("DONE\n")
