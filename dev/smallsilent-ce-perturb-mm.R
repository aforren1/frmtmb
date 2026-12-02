# Lane smallsilent, item 6254: the mm() assertion of
# tests/testthat/test-ce-levels.R ("an mm() term's members are grouping
# variables", one member observed and one new) over 20 ulp perturbations
# y * (1 + 2e-15 k) at boot seed 5, and over boot seeds 1..20 at k = 0.
#   Rscript dev/smallsilent-ce-perturb-mm.R
.libPaths(c("C:/Users/adf44/source/r/wt-smallsilent-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "\n")
width <- function(df) df$upper__ - df$lower__
nw <- 0L
wh <- function(expr) withCallingHandlers(expr, warning = function(w) {
  nw <<- nw + 1L
  cat("WARNING:", conditionMessage(w), "\n")
  invokeRestart("muffleWarning")
})
set.seed(43)
d <- data.frame(x = stats::rnorm(200),
                g1 = factor(sample(1:10, 200, TRUE)),
                g2 = factor(sample(1:10, 200, TRUE)))
u <- stats::rnorm(10, 0, 1)
d$y <- stats::rnorm(200, 1 + 0.5 * d$x + 0.5 * (u[d$g1] + u[d$g2]), 0.5)
one <- function(dk, seed) {
  fit <- wh(frm(bf(y ~ x + (1 | mm(g1, g2))), family = gaussian(), data = dk))
  at <- function(...) conditional_effects(fit, "x", resolution = 3,
                                          re_formula = NULL,
                                          conditions = list(g1 = "2"), ...)$x
  w <- wh(at())
  b <- wh(at(band = "boot", boot = 60, seed = seed))
  r <- width(b) / width(w)
  c(min = min(r), max = max(r),
    inside = all(b$lower__ <= w$estimate__ & w$estimate__ <= b$upper__))
}
ra <- t(vapply(0:20, function(k) {
  dk <- d
  dk$y <- d$y * (1 + 2e-15 * k)
  one(dk, 5)
}, numeric(3)))
cat(sprintf("MM_ULP 21 draws: min ratio %.3f max ratio %.3f inside %d of 21\n",
            min(ra[, 1]), max(ra[, 2]), sum(ra[, 3])))
rs <- t(vapply(1:20, function(s) one(d, s), numeric(3)))
cat(sprintf("MM_SEEDS 20 seeds: min ratio %.3f max ratio %.3f inside %d of 20\n",
            min(rs[, 1]), max(rs[, 2]), sum(rs[, 3])))
cat("WARNINGS", nw, "\ndone\n")
