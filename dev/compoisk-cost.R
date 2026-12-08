# Lane compoisk: the cost of the COM-Poisson families, either build.
# For each case: the tape build, 20 objective and 20 gradient calls, and
# a whole fit, each the minimum of 3 rounds; a poisson() fit of the same
# data is the control, whose time must not move between the arms.
#   COMPOISK_ARM=before Rscript dev/compoisk-cost.R > dev/compoisk-out/cost-before.txt
#   COMPOISK_ARM=after  Rscript dev/compoisk-cost.R > dev/compoisk-out/cost-after.txt
source("C:/Users/adf44/source/r/frmtmb-wt-compoisk/dev/compoisk-libs.R")
compoisk_header()
suppressPackageStartupMessages(library(frmtmb))
el <- function(expr) {
  t0 <- proc.time()[["elapsed"]]
  force(expr)
  proc.time()[["elapsed"]] - t0
}
best <- function(f, k = 3) min(vapply(seq_len(k), function(i) el(f()), 0))
draw <- function(mu, nu) vapply(mu, function(v) {
  k <- 0:(ceiling(v + 60 * sqrt((v + 1) / nu)) + 60)
  lw <- nu * (k * log(v) - lgamma(k + 1))
  sample(k, 1, prob = exp(lw - max(lw)))
}, 0)
set.seed(31)
n <- 400
for (m in c(20, 3000)) {
  x <- rnorm(n)
  g <- factor(rep(1:20, length.out = n))
  re <- rnorm(20, 0, 0.2)
  y <- draw(exp(log(m) + 0.1 * x + re[g]), 0.5)
  d <- data.frame(x, y, g, cc = rep(c(0, 1), n / 2))
  fams <- list(com_poisson = "com_poisson", compois = compois(),
               poisson = poisson())
  for (fn in names(fams)) {
    for (form in c("plain", "cens", "re")) {
      if (fn == "poisson" && form != "plain") next
      f <- switch(form, plain = bf(y ~ x), cens = bf(y | cens(cc) ~ x),
                  re = bf(y ~ x + (1 | g)))
      tb <- best(function() frm(f, family = fams[[fn]], data = d,
                                dry_run = "objective"))
      ob <- frm(f, family = fams[[fn]], data = d, dry_run = "objective")$obj
      p <- ob$par
      # a new point per call, so that no cache answers it
      tf <- best(function() for (i in 1:20) ob$fn(p * (1 + 1e-7 * i)))
      tg <- best(function() for (i in 1:20) ob$gr(p * (1 - 1e-7 * i)))
      fit <- NULL
      # one round of the slow fits at mean 3000
      tfit <- best(function() fit <<- frm(f, family = fams[[fn]], data = d),
                   k = if (m > 100) 1 else 3)
      cat(sprintf(paste0("mean %5g %-11s %-5s: tape %6.2f s, 20 fn %6.2f s, ",
                         "20 gr %6.2f s, fit %7.2f s | logLik %.8f conv %s\n"),
                  m, fn, form, tb, tf, tg, tfit, as.numeric(logLik(fit)),
                  paste(fit$opt$convergence, collapse = ",")))
    }
  }
}
cat("DONE cost\n")
