# Lane slopecenter, fix round 2, R7: which roundings of the trt * year
# fit (seed 9) warn on the present route (autoscale_route_b() replaced
# by NULL in this session) and on route (b), under the test file's
# conditions_of() (a stop at the maximum is a message there).
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
library(testthat)
ns <- asNamespace("frmtmb")
src <- readLines("tests/testthat/test-slope-center.R")
eval(parse(text = src[seq_len(grep("^test_that", src)[1] - 1L)]))
source("tests/testthat/helper-warnings.R")
swap <- function(name, value) {
  old <- get(name, envir = ns)
  unlockBinding(name, ns); assign(name, value, envir = ns)
  lockBinding(name, ns)
  old
}
fo <- y ~ trt + x + (1 + trt + x | g)
for (arm in c("built", "norb")) {
  old <- if (arm == "norb") swap("autoscale_route_b", function(...) NULL)
  for (k in 0:20) {
    d <- slopecenter_data("fac", 9)
    d$y <- d$y * (1 + 2e-15 * k)
    got <- suppressMessages(conditions_of(frm(fo, data = d)))
    cat(sprintf("%-5s k %2d rb %-5s warn %d %s\n", arm, k,
                !is.null(got$fit$opt$prefit_point), length(got$warnings),
                substr(paste(got$warnings, collapse = " || "), 1, 90)))
  }
  if (!is.null(old)) swap("autoscale_route_b", old)
}
