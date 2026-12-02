# Lane smallsilent, item 6084: where the tape's log(-expm1(-exp(-h)))
# loses its gradient and Hessian, in h alone.
#   Rscript dev/smallsilent-lsscan.R
.libPaths(c("C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(RTMB))
f <- function(p) log(-expm1(-exp(-p[1])))
tp <- RTMB::MakeTape(f, 1)
hf <- tp$jacfun()$jacfun()
gf <- tp$jacfun()
first_g <- NA
first_h <- NA
for (h in seq(300, 745, by = 0.5)) {
  g <- gf(h)
  hh <- hf(h)
  if (is.na(first_g) && !all(is.finite(g))) first_g <- h
  if (is.na(first_h) && !all(is.finite(hh))) first_h <- h
}
cat(sprintf("first nonfinite gradient at h %g, Hessian at h %g\n", first_g,
            first_h))
for (h in c(36, 40, 300, 354, 355, 500, 600, 700, 705)) {
  e <- exp(-h)
  cat(sprintf("h %g value %.17g -h-e/2 %.17g grad %.17g hess %.6g\n", h,
              tp(h), -h - e / 2, gf(h), hf(h)))
}
