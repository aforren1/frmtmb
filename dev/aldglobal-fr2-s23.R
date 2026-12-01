# Lane aldglobal, fix round 2: what the sigma ~ z fit of the short
# review's tinyE seed 23 says on the roundings where the S1 verdict was
# not "no maximum" (dev/aldglobal-fr2-ulps.R).
#   Rscript dev/aldglobal-fr2-s23.R
lib_arg <- "lane"
source("dev/aldglobal-common.R")
set.seed(7023)
x <- rnorm(9); z <- rnorm(9)
sdv <- exp(1.2 * z / max(1, sd(z)))
d0 <- data.frame(x = x, z = z, y = 1 + 0.5 * x + sdv * rnorm(9))
for (k in 0:5) {
  d <- d0
  d$y <- d0$y * (1 + 2e-15 * k)
  r <- cap(frm(bf(y ~ x, sigma ~ z), family = asym_laplace(), data = d))
  f <- r$v
  ce <- f$opt$ald_cert
  cat(sprintf("k %d code %d global %s q %.3g ll %.8f | search p %s value %s end %s\n",
              k, f$opt$convergence, isTRUE(ce$global),
              ns$eval_dpars(f)[[1]]$quantile[1], as.numeric(logLik(f)),
              format(ce$search$p %||% NA, digits = 4),
              format(ce$search$value %||% NA, digits = 10),
              format(ce$search$end %||% NA)))
  cat("   why:", substr(ce$local %||% ce$why %||% "", 1, 200), "\n")
}
cat("DONE\n")
