# Lane ordinal, fix round 1: NEWS and ord_q() after probit's split.
f <- "C:/Users/adf44/source/r/frmtmb-wt-ordinal/NEWS.md"
s <- paste(readLines(f), collapse = "\n")
a <- "* BREAKING: the `probit` link's log odds, which the ordinal families and
  the binomial-type densities read, now continues past a linear
  predictor of 1000 with the normal tail's log term, as brms 2.24.0's
  `log_Phi()` does, so a fit that reaches past 1000 moves. The leading
  term alone, used before, was 2.3 off at 1e4 (4.6e-8 relative), and
  its derivative 1e-6 off at 1000. Inside 1000 it is unchanged bit for
  bit."
b <- "* BREAKING: under the `probit` link the ordinal families read the
  normal tail's log term past a linear predictor of 1000, as brms
  2.24.0's `log_Phi()` does, so an ordinal fit that reaches past 1000
  moves. The leading term alone, used before and still by the
  binomial-type densities, was 2.3 off at 1e4 (4.6e-8 relative), and
  its derivative 1e-6 off at 1000. Inside 1000 it is unchanged bit for
  bit."
stopifnot(grepl(a, s, fixed = TRUE))
writeLines(strsplit(sub(a, b, s, fixed = TRUE), "\n")[[1]], f)
f <- "C:/Users/adf44/source/r/frmtmb-wt-ordinal/R/families.R"
s <- paste(readLines(f), collapse = "\n")
a <- "#' cauchit and cloglog carry a form for the ordinal families only, so"
b <- "#' cauchit, cloglog and probit carry a form for the ordinal families
#' only, so"
stopifnot(grepl(a, s, fixed = TRUE))
s <- sub(a, b, s, fixed = TRUE)
a <- "#' upper clamp makes a certain category's derivative 0 rather than NaN
#' (dev/ordinal-r87-fx-prof2.R has the cost per row)."
b <- "#' upper clamp makes a certain category's derivative 0 rather than NaN,
#' and probit's reads the tail's log term past 1000
#' (dev/ordinal-r87-fx-prof2.R has the cost per row)."
stopifnot(grepl(a, s, fixed = TRUE))
writeLines(strsplit(sub(a, b, s, fixed = TRUE), "\n")[[1]], f)
cat("N2 DONE\n")
