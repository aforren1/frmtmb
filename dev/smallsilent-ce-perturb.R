# Lane smallsilent, item 6254: do the new assertions of
# tests/testthat/test-ce-levels.R hold on every rounding and over boot
# seeds? (a) "the boot band at an observed level carries its
# conditional variance": ratio boot / Wald over 20 ulp perturbations
# y * (1 + 2e-15 k) at boot seed 2, and over boot seeds 1..30 at k = 0.
# (b) "rows mixing a level and NA": the lev2 ratio over the same 20
# perturbations, and the identity of the unset rows.
#   Rscript dev/smallsilent-ce-perturb.R <lane|base>
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] == "lane") "C:/Users/adf44/source/r/wt-smallsilent-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "\n")
width <- function(df) df$upper__ - df$lower__
at_g <- function(fit, cond, ...) {
  conditional_effects(fit, "x", resolution = 3, re_formula = NULL,
                      conditions = cond, ...)$x
}
nw <- 0L
wh <- function(expr) withCallingHandlers(expr, warning = function(w) {
  nw <<- nw + 1L
  cat("WARNING:", conditionMessage(w), "\n")
  invokeRestart("muffleWarning")
})
set.seed(100)
d <- data.frame(x = stats::rnorm(60), g = factor(rep(1:30, each = 2)))
d$y <- 1 + 0.5 * d$x + stats::rnorm(30)[d$g] + stats::rnorm(60, sd = 2)
cond <- data.frame(g = "10")
ra <- NULL
for (k in 0:20) {
  dk <- d
  dk$y <- d$y * (1 + 2e-15 * k)
  fit <- wh(frm(bf(y ~ x + (1 | g)), family = gaussian(), data = dk))
  w <- wh(at_g(fit, cond))
  b <- wh(at_g(fit, cond, band = "boot", boot = 100, seed = 2))
  r <- width(b) / width(w)
  inside <- all(b$lower__ <= w$estimate__ & w$estimate__ <= b$upper__)
  ra <- rbind(ra, c(k = k, min = min(r), max = max(r), inside = inside))
}
cat(sprintf("A_ULP 21 draws: min ratio %.3f max ratio %.3f inside %d of 21\n",
            min(ra[, "min"]), max(ra[, "max"]), sum(ra[, "inside"])))
fit <- frm(bf(y ~ x + (1 | g)), family = gaussian(), data = d)
w <- at_g(fit, cond)
rs <- NULL
for (s in 1:30) {
  b <- wh(at_g(fit, cond, band = "boot", boot = 100, seed = s))
  r <- width(b) / width(w)
  inside <- all(b$lower__ <= w$estimate__ & w$estimate__ <= b$upper__)
  rs <- rbind(rs, c(min = min(r), max = max(r), inside = inside))
}
cat(sprintf(paste("A_SEEDS 30 seeds: min ratio %.3f max ratio %.3f mean",
                  "of mins %.3f sd %.3f inside %d of 30\n"),
            min(rs[, "min"]), max(rs[, "max"]), mean(rs[, "min"]),
            sd(rs[, "min"]), sum(rs[, "inside"])))
# (b) the mixed-rows test's data
set.seed(21)
d2 <- data.frame(x = stats::rnorm(80), g = factor(rep(1:8, 10)))
d2$y <- stats::rnorm(80, 1 + 0.5 * d2$x + stats::rnorm(8, 0, 2)[d2$g], 1)
c2 <- data.frame(g = factor(c("2", NA), levels = levels(d2$g)))
rownames(c2) <- c("lev2", "unset")
rb <- NULL
for (k in 0:20) {
  dk <- d2
  dk$y <- d2$y * (1 + 2e-15 * k)
  f2 <- wh(frm(bf(y ~ x + (1 | g)), family = gaussian(), data = dk))
  lev2 <- wh(at_g(f2, list(g = factor("2", levels = 1:8))))
  bm <- wh(at_g(f2, c2, band = "boot", boot = 30, seed = 1))
  bu <- wh(at_g(f2, list(), band = "boot", boot = 30, seed = 1))
  r <- width(bm[bm$cond__ == "lev2", ]) / width(lev2)
  same <- identical(bm$upper__[bm$cond__ == "unset"], bu$upper__)
  rb <- rbind(rb, c(min = min(r), max = max(r), same = same))
}
cat(sprintf("B_ULP 21 draws: min ratio %.3f max ratio %.3f unset identical %d of 21\n",
            min(rb[, "min"]), max(rb[, "max"]), sum(rb[, "same"])))
cat("WARNINGS", nw, "\n")
cat("done\n")
