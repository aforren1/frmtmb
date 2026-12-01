# Lane slopecenter, fix round 2: the cost of the joint precision on the
# centered tape (centered_joint()) and of rebuilding the centered tape
# after the fit (R5). Per case: elapsed seconds of frm(), of the first
# sdr_of() and of fitted(), as built and with centered_joint()
# returning NULL in the session; medians of 3 runs.
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cj <- get("centered_joint", envir = ns)
set_cj <- function(v) {
  unlockBinding("centered_joint", ns)
  assign("centered_joint", v, envir = ns)
  lockBinding("centered_joint", ns)
}
src <- readLines("tests/testthat/test-slope-center.R")
eval(parse(text = src[seq_len(grep("^conditions_of", src) - 1L)]))
q <- function(expr) suppressWarnings(suppressMessages(expr))
el <- function(expr) system.time(expr)[["elapsed"]]
big <- function(seed, s, ng) {
  set.seed(seed)
  g <- factor(rep(seq_len(ng), each = 15))
  n <- length(g)
  z <- stats::rnorm(n)
  eta <- 0.5 + stats::rnorm(ng, 0, 0.5)[g] +
    stats::rnorm(ng, 0, 0.5)[g] * z + 0.3 * z
  data.frame(g = g, x = 2000 + s * z, y = eta + stats::rnorm(n))
}
for (cs in list(list(20, 3), list(20, 0.1), list(200, 3), list(1000, 3))) {
  d <- big(12, cs[[2]], cs[[1]])
  for (arm in c("built", "nojoint")) {
    set_cj(if (arm == "built") cj else function(...) NULL)
    tt <- replicate(3, {
      t1 <- el(f <- q(frm(y ~ x + (1 + x | g), data = d)))
      t2 <- el(q(ns$sdr_of(f)))
      t3 <- el(q(fitted(f)))
      c(t1, t2, t3)
    })
    m <- apply(tt, 1, stats::median)
    cat(sprintf("groups %4d s %-4g %-7s frm %.2f s | sdr_of %.2f s | fitted %.2f s\n",
                cs[[1]], cs[[2]], arm, m[1], m[2], m[3]))
  }
}
