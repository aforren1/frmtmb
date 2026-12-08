# Lane compoisk, fix round: where a per-row evaluation spends its time.
# Rprof of 20 objective + gradient pairs at new points, com_poisson and
# compois, plain and random-intercept models of dev/compoisk-cost.R at
# mean 20 (seed 31, n 400).
#   Rscript dev/compoisk-prof5.R > dev/compoisk-out/prof5.txt
source("C:/Users/adf44/source/r/frmtmb-wt-compoisk/dev/compoisk-libs.R")
compoisk_header()
suppressPackageStartupMessages(library(frmtmb))
draw <- function(mu, nu) vapply(mu, function(v) {
  k <- 0:(ceiling(v + 60 * sqrt((v + 1) / nu)) + 60)
  lw <- nu * (k * log(v) - lgamma(k + 1))
  sample(k, 1, prob = exp(lw - max(lw)))
}, 0)
set.seed(31)
n <- 400
x <- rnorm(n)
g <- factor(rep(1:20, length.out = n))
re <- rnorm(20, 0, 0.2)
y <- draw(exp(log(20) + 0.1 * x + re[g]), 0.5)
d <- data.frame(x, y, g)
pf <- file.path(compoisk_wt, "dev/compoisk-out/prof5.out")
for (fam in list("com_poisson", compois())) {
  for (f in list(bf(y ~ x), bf(y ~ x + (1 | g)))) {
    ob <- frm(f, family = fam, data = d, dry_run = "objective")$obj
    p <- ob$par
    Rprof(pf, interval = 0.005)
    t0 <- proc.time()[["elapsed"]]
    for (i in 1:20) { ob$fn(p * (1 + 1e-6 * i)); ob$gr(p * (1 + 1e-6 * i)) }
    el <- proc.time()[["elapsed"]] - t0
    Rprof(NULL)
    s <- summaryRprof(pf)
    cat("\n####", if (is.character(fam)) fam else fam$family,
        length(ob$env$random) > 0, sprintf("%.2f s", el), "\n")
    print(utils::head(s$by.self, 12))
  }
}
