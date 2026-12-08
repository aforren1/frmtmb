# Lane compoisk, fix round: one case of the cost table per process, so a
# driver can alternate the arms case by case in one window. The data are
# dev/compoisk-cost.R's (seed 31, n 400, dispersion 0.5, 0.1 x and a
# 20-level random intercept of sd 0.2 in the draws), the mode-150 case
# is dev/compoisk-fit3.R's (seed 88), and the observation-level cases
# are the review's dev/reviews/compoisk-rv-6.R (seed 808, q = n).
#   COMPOISK_ARM=before|after Rscript dev/compoisk-cost2.R <case> <family> <form>
#   case: 20 | 3000 | lap150 | obs500 | obs1500 ; form: plain | cens | re
source("C:/Users/adf44/source/r/frmtmb-wt-rel088/dev/rel088-kt/compoisk-compoisk-libs.R")
suppressPackageStartupMessages(library(frmtmb))
a <- commandArgs(TRUE)
case <- a[1]
fn <- a[2]
form <- a[3]
el <- function(expr) {
  t0 <- proc.time()[["elapsed"]]
  force(expr)
  proc.time()[["elapsed"]] - t0
}
draw <- function(mu, nu) vapply(mu, function(v) {
  k <- 0:(ceiling(v + 60 * sqrt((v + 1) / nu)) + 60)
  lw <- nu * (k * log(v) - lgamma(k + 1))
  sample(k, 1, prob = exp(lw - max(lw)))
}, 0)
fam <- if (fn == "compois") compois() else "com_poisson"
if (case %in% c("20", "3000")) {
  set.seed(31)
  n <- 400
  for (m in c(20, 3000)) {
    x <- rnorm(n)
    g <- factor(rep(1:20, length.out = n))
    re <- rnorm(20, 0, 0.2)
    y <- draw(exp(log(m) + 0.1 * x + re[g]), 0.5)
    d <- data.frame(x, y, g, cc = rep(c(0, 1), n / 2))
    if (m == as.numeric(case)) break
  }
  f <- switch(form, plain = bf(y ~ x), cens = bf(y | cens(cc) ~ x),
              re = bf(y ~ x + (1 | g)))
} else if (case == "lap150") {
  set.seed(88)
  n <- 400
  x <- rnorm(n)
  y <- draw(exp(log(150) + 0.1 * x), 3)
  d <- data.frame(x, y)
  f <- if (fn == "compois") bf(y ~ x, nu ~ 1) else bf(y ~ x, shape ~ 1)
} else {
  set.seed(808)
  for (q in c(500, 1500)) {
    x <- rnorm(q)
    g <- factor(seq_len(q))
    y <- draw(exp(1.5 + 0.3 * x + rnorm(q, 0, 0.3)), 1.5)
    if (case == paste0("obs", q)) break
  }
  d <- data.frame(x, y, g)
  f <- bf(y ~ x + (1 | g))
}
ob <- frm(f, family = fam, data = d, dry_run = "objective")$obj
p <- ob$par
tf <- el(for (i in 1:5) ob$fn(p * (1 + 1e-7 * i)))
tg <- el(for (i in 1:5) ob$gr(p * (1 - 1e-7 * i)))
nnz <- if (length(ob$env$random)) {
  length(ob$env$spHess(ob$env$last.par.best, random = TRUE)@x)
} else NA
fit <- NULL
tfit <- el(fit <- frm(f, family = fam, data = d))
cat(sprintf(paste0("COST %s %s %-6s %-11s %-5s | 5 fn %.2f s, 5 gr %.2f s, ",
                   "fit %.2f s, nnz %s | logLik %.10f\n"),
            compoisk_arm, format(Sys.time(), "%H:%M:%S"), case, fn, form,
            tf, tg, tfit, nnz, as.numeric(logLik(fit))))
