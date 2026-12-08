# Review of lane routeb: the Newton headroom with the boundary held
# (conv_headroom()) that se_boundary_stop() reads, at the standardized
# twin of each boundary fit (the pre-fit's coordinates up to scale).
# se_boundary_stop() accepts a stop whose headroom is NA.
# Usage: Rscript dev/routeb-review-room.R <lib|r28>
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] == "lib") "C:/Users/adf44/source/r/wt-routeb-lib",
            "C:/Users/adf44/source/r/rellib-r28",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("arm", a[1], "frmtmb", as.character(packageVersion("frmtmb")),
    "lib:", dirname(find.package("frmtmb")), "\n")
bnd <- function(seed) {
  set.seed(seed)
  g <- factor(rep(1:20, each = 15))
  z <- stats::rnorm(300)
  b0 <- stats::rnorm(20, 0, 0.6)
  data.frame(g = g, x = 2000 + 3 * z,
             y = 0.5 + b0[g] + 0.5 * b0[g] * z + 0.3 * z + stats::rnorm(300))
}
neg <- function(seed) {
  set.seed(seed)
  ng <- 25
  per <- 12
  g <- factor(rep(seq_len(ng), each = per))
  n <- ng * per
  z <- stats::rnorm(n)
  b0 <- stats::rnorm(ng, 0, 0.6)
  data.frame(g = g, x = 1990 + 5 * z,
             y = 1 + b0[g] - 0.7 * b0[g] * z + 0.2 * z + stats::rnorm(n))
}
for (cs in list(list("bnd", 1), list("bnd", 3), list("bnd", 5),
                list("neg", 1), list("neg", 3), list("neg", 5))) {
  d <- if (cs[[1]] == "bnd") bnd(cs[[2]]) else neg(cs[[2]])
  d$x <- (d$x - mean(d$x)) / sd(d$x)
  fo <- if (cs[[1]] == "bnd") y ~ 1 + (1 + x | g) else y ~ x + (1 + x | g)
  z <- suppressMessages(suppressWarnings(frm(fo, data = d)))
  gv <- ns$fit_outer_gr(z)
  room <- tryCatch(ns$conv_headroom(z, gv), error = function(e) conditionMessage(e))
  cat(sprintf("%s seed %d code %d gmax %.3g | conv_headroom %s | se_boundary_stop cached %s\n",
              cs[[1]], cs[[2]], z$opt$convergence, max(abs(gv)),
              format(room), format(z$cache$se_boundary_stop)))
}
cat("END\n")
