# Lane compoisk, fix round: cmp_row() calls and atomic nodes per
# objective of the plain models of dev/compoisk-cost.R at mean 20.
source("C:/Users/adf44/source/r/frmtmb-wt-compoisk/dev/compoisk-libs.R")
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
tally <- new.env(); tally$rows <- 0; tally$ids <- 0
orig <- ns$cmp_row
unlockBinding("cmp_row", ns)
assign("cmp_row", function(...) { tally$rows <- tally$rows + 1; orig(...) }, envir = ns)
oid <- ns$cmp_ids
unlockBinding("cmp_ids", ns)
assign("cmp_ids", function(n) { tally$ids <- tally$ids + n; oid(n) }, envir = ns)
set.seed(31)
n <- 400
x <- rnorm(n)
y <- rpois(n, 20)
d <- data.frame(x, y)
for (fam in list("com_poisson", compois())) {
  tally$ids <- 0
  ob <- frm(bf(y ~ x), family = fam, data = d, dry_run = "objective")$obj
  cat("ids allocated while taping:", tally$ids, "\n")
  p <- ob$par
  for (i in 1:3) {
    tally$rows <- 0; ob$fn(p * (1 + 1e-6 * i)); a <- tally$rows
    tally$rows <- 0; ob$gr(p * (1 + 1e-6 * i)); b <- tally$rows
    cat("cmp_row calls: fn", a, "gr", b, "\n")
  }
}
