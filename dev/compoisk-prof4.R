# Lane compoisk: the installed cmp_level() (orders as many as the last 8
# calls asked for; "ahead 0" below) against the fixed rule k + 1
# ("ahead 1"). Otherwise as dev/compoisk-prof3.R: does computing one more derivative order ahead in
# cmp_level() save passes over the terms in a random-effects fit? Counts
# cmp_sums() calls and times 5 objective + gradient pairs, with the
# installed rule (order k + 1) and with order k + 2, on the
# random-effects models of dev/compoisk-cost.R at mean 20 (seed 31), and
# 40 pairs of the plain models.
#   Rscript dev/compoisk-prof3.R > dev/compoisk-out/prof3.txt
source("C:/Users/adf44/source/r/frmtmb-wt-compoisk/dev/compoisk-libs.R")
compoisk_header()
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
tally <- new.env(); tally$calls <- 0
orig_sums <- ns$cmp_sums
unlockBinding("cmp_sums", ns)
assign("cmp_sums", function(...) { tally$calls <- tally$calls + 1; orig_sums(...) }, envir = ns)
lvl <- function(ahead) {
  f <- function(x, k) {
    hit <- NULL
    for (e in ns$compois_cache$recent) {
      if (e$order >= k && identical(e$x, x)) { hit <- e; break }
    }
    if (is.null(hit)) {
      p <- ns$cmp_unpack(x)
      ord <- min(4L, k + AHEAD)
      r <- ns$cmp_sums(p$llam, p$nu, p$lo, p$hi, p$kind, ord)
      hit <- list(x = x, order = ord, val = r$val, der = r$der)
      assign("recent", c(list(hit), utils::head(ns$compois_cache$recent, 3L)),
             envir = ns$compois_cache)
    }
    if (k == 0L) hit$val else as.vector(hit$der[[k]])
  }
  body(f) <- do.call(substitute, list(body(f), list(AHEAD = ahead)))
  environment(f) <- ns
  f
}
draw <- function(mu, nu) vapply(mu, function(v) {
  k <- 0:(ceiling(v + 60 * sqrt((v + 1) / nu)) + 60)
  lw <- nu * (k * log(v) - lgamma(k + 1))
  sample(k, 1, prob = exp(lw - max(lw)))
}, 0)
set.seed(31)
n <- 400
x <- rnorm(n); g <- factor(rep(1:20, length.out = n)); re <- rnorm(20, 0, 0.2)
d <- data.frame(x, y = draw(exp(log(20) + 0.1 * x + re[g]), 0.5), g)
forms <- list(re = bf(y ~ x + (1 | g)), plain = bf(y ~ x))
unlockBinding("cmp_level", ns)
installed <- ns$cmp_level
for (ahead in c(1L, 0L, 1L, 0L)) {
  assign("cmp_level", if (ahead == 0L) installed else lvl(ahead), envir = ns)
  for (fam in list("com_poisson", compois())) for (fo in names(forms)) {
    ob <- frm(forms[[fo]], family = fam, data = d, dry_run = "objective")$obj
    p <- ob$par
    tally$calls <- 0
    t0 <- proc.time()[["elapsed"]]
    for (i in 1:(if (fo == "plain") 40 else 5)) { ob$fn(p * (1 + 1e-6 * i)); ob$gr(p * (1 + 1e-6 * i)) }
    cat(sprintf("ahead %d %-11s: %3d sums calls, %.2f s, fn %.10f\n", ahead,
                if (is.character(fam)) fam else fam$family, tally$calls,
                proc.time()[["elapsed"]] - t0, ob$fn(p)))
  }
}
