# Lane quadanchor: what one score() call costs (a rule taped at a point
# and evaluated there, as quad_fit()'s `score` does), against the time of
# the whole fit. Interleaved blocks of score calls and of a control (the
# fit's own objective evaluated at the same point), each block grown past
# 1.2 s, minimum of 5 rounds.
#   Rscript dev/quadanchor-cost.R <lib|base> <case> [k]
a <- commandArgs(TRUE)
lib <- "C:/Users/adf44/source/r/wt-quadanchor-lib"
.libPaths(c(if (a[1] == "lib") lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
case <- a[2]
k <- if (length(a) > 2) as.integer(a[3]) else 0L
src <- readLines("dev/quadanchor-probe.R")
eval(parse(text = src[grep("^sn <- ", src):(grep("^m <- make", src) - 1L)]))
m <- make(case)
d <- m$d
d$y <- d$y * (1 + 2e-15 * k)
fits <- numeric()
for (r in 1:3) {
  t0 <- proc.time()[["elapsed"]]
  f <- suppressWarnings(suppressMessages(
    frm(m$fo, family = skew_normal(), data = d, quadrature = TRUE,
        start = list(betad = m$start))))
  fits <- c(fits, proc.time()[["elapsed"]] - t0)
}
cat("lib:", dirname(find.package("frmtmb")), "\n")
cat(sprintf("fit seconds: %s\n", paste(format(fits, digits = 3),
                                        collapse = " ")))
# a point a rule tapes at: the Laplace escape's point if the estimate ran
# off; the estimate otherwise
lap <- suppressWarnings(frm(m$fo, family = skew_normal(), data = d,
                            start = list(betad = m$start)))
qfn <- ns$quad_reanchored_fn(f)
obj_at <- attr(qfn, "obj_at")
p <- f$opt$par
if (!is.finite(qfn(p))) p <- lap$opt$par
score <- function(q) {
  o <- obj_at(q)
  o$fn(q)
}
cat("score at the point:", score(p), "\n")
blk <- function(fun, n) {
  t0 <- proc.time()[["elapsed"]]
  for (i in seq_len(n)) fun(p)
  proc.time()[["elapsed"]] - t0
}
n <- 1L
while (blk(score, n) < 1.2) n <- n * 2L
nc <- 1L
while (blk(f$obj$fn, nc) < 1.2) nc <- nc * 2L
ts <- tc <- numeric()
for (r in 1:5) {
  ts <- c(ts, blk(score, n) / n)
  tc <- c(tc, blk(f$obj$fn, nc) / nc)
}
cat(sprintf("score: %d calls per block, min %.4f s per call; control fn: %.6f s per call\n",
            n, min(ts), min(tc)))
cat(sprintf("score per call / fastest fit: %.4f\n", min(ts) / min(fits)))
