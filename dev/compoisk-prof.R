# Lane compoisk: where an objective and gradient evaluation spends its
# time, by Rprof, for the com_poisson and compois models of
# dev/compoisk-cost.R at mean 20 (plain and right-censored).
#   Rscript dev/compoisk-prof.R > dev/compoisk-out/prof.txt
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
y <- draw(exp(log(20) + 0.1 * x), 0.5)
d <- data.frame(x, y, cc = rep(c(0, 1), n / 2))
pf <- file.path(compoisk_wt, "dev/compoisk-out/prof.out")
for (case in list(list("com_poisson", bf(y ~ x), "plain"),
                  list("com_poisson", bf(y | cens(cc) ~ x), "cens"),
                  list(compois(), bf(y ~ x), "plain"))) {
  ob <- frm(case[[2]], family = case[[1]], data = d,
            dry_run = "objective")$obj
  p <- ob$par
  Rprof(pf, interval = 0.002)
  for (i in 1:40) {
    ob$fn(p * (1 + 1e-7 * i))
    ob$gr(p * (1 + 1e-7 * i))
  }
  Rprof(NULL)
  s <- summaryRprof(pf)
  cat("\n####", if (is.character(case[[1]])) case[[1]] else case[[1]]$family,
      case[[3]], " total", s$sampling.time, "s\n")
  print(utils::head(s$by.self, 15))
  print(utils::head(s$by.total[grepl("cmp_", rownames(s$by.total)), ], 12))
}
cat("DONE prof\n")
