# Lane compoisk: where a slow evaluation spends its time. For the models
# of dev/compoisk-cost.R (seed 31, n = 400, dispersion 0.5): calls of
# cmp_sums() per objective and per gradient, rows and terms summed per
# call (counted from the pieces it builds), solve iterations, tape size,
# and an Rprof of 5 objective + gradient pairs.
#   Rscript dev/compoisk-prof2.R > dev/compoisk-out/prof2b.txt
source("C:/Users/adf44/source/r/frmtmb-wt-compoisk/dev/compoisk-libs.R")
compoisk_header()
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
tally <- new.env()
reset <- function() {
  tally$calls <- 0; tally$rows <- 0; tally$terms <- 0; tally$order <- 0
  tally$solve <- 0
}
orig_chunk <- ns$cmp_chunk
orig_sums <- ns$cmp_sums
orig_solve <- ns$cmp_solve
unlockBinding("cmp_chunk", ns)
assign("cmp_chunk", function(P, ...) {
  tally$terms <- tally$terms + sum(P$cnt)
  orig_chunk(P, ...)
}, envir = ns)
unlockBinding("cmp_sums", ns)
assign("cmp_sums", function(llam, ...) {
  tally$calls <- tally$calls + 1
  tally$rows <- tally$rows + length(llam)
  orig_sums(llam, ...)
}, envir = ns)
unlockBinding("cmp_solve", ns)
assign("cmp_solve", function(...) {
  tally$solve <- tally$solve + 1
  orig_solve(...)
}, envir = ns)
draw <- function(mu, nu) vapply(mu, function(v) {
  k <- 0:(ceiling(v + 60 * sqrt((v + 1) / nu)) + 60)
  lw <- nu * (k * log(v) - lgamma(k + 1))
  sample(k, 1, prob = exp(lw - max(lw)))
}, 0)
set.seed(31)
n <- 400
pf <- file.path(compoisk_wt, "dev/compoisk-out/prof2.out")
for (m in c(20, 3000)) {
  x <- rnorm(n)
  g <- factor(rep(1:20, length.out = n))
  re <- rnorm(20, 0, 0.2)
  y <- draw(exp(log(m) + 0.1 * x + re[g]), 0.5)
  d <- data.frame(x, y, g, cc = rep(c(0, 1), n / 2))
  for (fn in c("com_poisson", "compois")) {
    fam <- if (fn == "compois") compois() else fn
    for (form in c("plain", "cens", "re")) {
      f <- switch(form, plain = bf(y ~ x), cens = bf(y | cens(cc) ~ x),
                  re = bf(y ~ x + (1 | g)))
      ob <- frm(f, family = fam, data = d, dry_run = "objective")$obj
      p <- ob$par
      reset(); ob$fn(p * (1 + 1e-7))
      a <- c(tally$calls, tally$rows, tally$terms, tally$solve)
      reset(); ob$gr(p * (1 + 2e-7))
      b <- c(tally$calls, tally$rows, tally$terms, tally$solve)
      cat(sprintf(paste0("mean %4g %-11s %-5s | fn: %3d sums calls, %7d rows, %9d terms, %2d solves",
                         " | gr: %3d calls, %7d rows, %9d terms, %2d solves\n"),
                  m, fn, form, a[1], a[2], a[3], a[4], b[1], b[2], b[3], b[4]))
      if (m == 3000 && form != "cens") {
        Rprof(pf, interval = 0.005)
        for (i in 1:3) { ob$fn(p * (1 + 1e-6 * i)); ob$gr(p * (1 + 1e-6 * i)) }
        Rprof(NULL)
        s <- summaryRprof(pf)
        cat("  Rprof 3 fn+gr:", s$sampling.time, "s; self time:\n")
        print(utils::head(s$by.self, 8))
      }
    }
  }
}
cat("DONE prof2\n")
