# Lane ordmix, backlog 5597, fourth step: the second derivative of an
# interior category's log probability along a threshold's log gap, on
# the tape. ord_log_interior(a, b, gap_floor = TRUE) with a = t + exp(r),
# b = t (the logit, disc 1): value, gradient and Hessian in r by RTMB,
# at gaps exp(r) from 1e-2 down to 1e-300.
#   Rscript dev/ordmix-r86-lss.R <arm>
args <- commandArgs(trailingOnly = TRUE)
libs <- c("C:/Users/adf44/source/r/rellib-r23",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (length(args) && args[1] == "lane") {
  libs <- c("C:/Users/adf44/source/r/wt-ordmix-lib", libs)
}
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), "\n")
ns <- asNamespace("frmtmb")
f <- function(p) {
  a <- p[2] + exp(p[1])
  b <- p[2]
  ns$ord_log_interior(a, b, gap_floor = TRUE)
}
tp <- RTMB::MakeTape(f, c(-3, 0.5))
J <- tp$jacfun()
H <- J$jacfun()
for (r in c(-5, -10, -20, -30, -31.9, -32, -33, -36, -40, -50, -100, -300,
            -690)) {
  p <- c(r, 0.5)
  cat(sprintf("log gap %7.1f | value %.6g | gradient %s | Hessian %s\n", r,
              tp(p), paste(signif(J(p), 4), collapse = " "),
              paste(signif(H(p), 4), collapse = " ")))
}
# the pieces: logspace_sub(0, z) alone, z = -exp(r)
g <- function(p) RTMB::logspace_sub(0 * p[1], -exp(p[1]))
tg <- RTMB::MakeTape(g, -3)
Jg <- tg$jacfun()
Hg <- Jg$jacfun()
for (r in c(-20, -30, -31.9, -33, -36, -40)) {
  cat(sprintf("logspace_sub(0, -exp(%5.1f)) | value %.6g | d %.6g | d2 %.6g\n",
              r, tg(r), Jg(r), Hg(r)))
}
cat("DONE\n")
