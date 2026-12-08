# Review of lane slopes2: the "guard's condition absent" case of the new
# test in test-autoscale.R (bulk_data(seed, "dose") moved to 0), seeds 1 to
# 10: is the default, which stays bit for bit autoscale = FALSE there, at
# the maximum? Affine twins the model absorbs: (x - mean)/sd, x/mad,
# (x - median)/mad.
# Usage: Rscript dev/reviews/slopes2-rv-absent.R <lib|base>
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] == "lib") "C:/Users/adf44/source/r/wt-slopes2-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm", a[1], "frmtmb", as.character(packageVersion("frmtmb")),
    "lib:", dirname(find.package("frmtmb")), "\n")
bulk_data <- function(seed, kind) {
  set.seed(seed)
  g <- factor(rep(1:20, each = 15))
  z <- stats::rnorm(300)
  b0 <- stats::rnorm(20, 0, 0.5)
  b1 <- stats::rnorm(20, 0, 0.5)
  y <- 0.5 + b0[g] + (0.3 + b1[g]) * z + stats::rnorm(300)
  x <- if (kind == "dose") 5 + 0.1 * z else 2000 + 3 * z
  if (kind == "dose") {
    x[c(7, 150, 290)] <- 50
  } else {
    x[seq_len(300) %% 10 < 3] <- 0
  }
  data.frame(g = g, x = x, y = y)
}
q <- function(expr) {
  w <- 0L
  b <- 0L
  f <- withCallingHandlers(expr, warning = function(c) {
    w <<- w + 1L
    invokeRestart("muffleWarning")
  }, message = function(m) {
    if (grepl("^Boundary", conditionMessage(m))) b <<- b + 1L
    invokeRestart("muffleMessage")
  })
  c(ll = as.numeric(logLik(f)), w = w, bd = b, as = isTRUE(f$autoscaled))
}
fo <- y ~ x + (1 + x | g)
for (seed in 1:10) {
  d <- bulk_data(seed, "dose")
  d$x <- d$x - 5
  tw <- list(std = (d$x - mean(d$x)) / sd(d$x), mad = d$x / mad(d$x),
             rob = (d$x - median(d$x)) / mad(d$x))
  r <- lapply(tw, function(x) { dd <- d; dd$x <- x; q(frm(fo, data = dd)) })
  D <- q(frm(fo, data = d))
  best <- max(D[["ll"]], vapply(r, function(e) e[["ll"]], 0))
  cat(sprintf("seed %2d ratio %.3f | D %.6f (as %d, warn %d, bd %d) gap %.3g | std gap %.3g | x/mad gap %.3g | robust gap %.3g\n",
              seed, frmtmb:::autoscale_bulk_ratio(d$x), D[["ll"]], D[["as"]], D[["w"]], D[["bd"]],
              best - D[["ll"]], best - r$std[["ll"]], best - r$mad[["ll"]],
              best - r$rob[["ll"]]))
}
cat("END\n")
