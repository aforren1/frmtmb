# Lane gpby (round of 2026-12-03), item 2: the assertion of the new test
# "the levels of gp(x, by = f) find their length scales together"
# (tests/testthat/test-gp-by.R) on y * (1 + 2e-15 k), k = 0 to 20, so a
# pass does not rest on one rounding. Prints the gap of each fit to the
# closed form's maximum (best of the test's two starts) and the test's
# bound, 1e-6 * |closed form|.
#   Rscript dev/gpby-r87-ulp.R <arm>
arm <- commandArgs(TRUE)[1]
libs <- switch(arm,
  after = c("C:/Users/adf44/source/r/rellib-r26",
            "C:/Users/adf44/source/r/uplib-r87"),
  before = c("C:/Users/adf44/source/r/rellib-r25",
             "C:/Users/adf44/source/r/uplib-r87"))
.libPaths(c(libs, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("ARM", arm, "| frmtmb", format(packageVersion("frmtmb")), "at",
    find.package("frmtmb"), "| BLAS", extSoftVersion()[["BLAS"]], "\n")
cat("KT header frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "brms", format(packageVersion("brms")), find.package("brms"), "\n")
src <- readLines("tests/testthat/test-gp-by.R")
# the helpers at the top of the test file, up to the first test_that()
eval(parse(text = src[seq_len(grep("^test_that", src)[1] - 1L)]))
set.seed(74111)
x <- sort(round(stats::runif(80L, 0, 10), 4))
z <- stats::rnorm(80L)
e <- 0.02 * stats::rnorm(80L)
g <- factor(sample(c("a", "b"), 80L, TRUE))
d0 <- data.frame(x = x, g = g, y = sin(7 * x) + 0.2 * x + e)
pass <- 0L
for (k in 0:20) {
  d <- d0
  d$y <- d0$y * (1 + 2e-15 * k)
  w <- character()
  t0 <- proc.time()[[3]]
  fit <- withCallingHandlers(frm(bf(y ~ g + gp(x, by = g)), data = d),
    warning = function(c) {
      w <<- c(w, class(c)[1]); invokeRestart("muffleWarning")
    })
  el <- proc.time()[[3]] - t0
  sub <- gpby_sub(d, "g")
  nll <- function(p) {
    tryCatch(gpby_ref_nll(d$y, p[1] + p[2] * (d$g == "b"),
                          gpby_ref_cov(d$x, sub, exp(p[3:4]), exp(p[5:6]),
                                       exp(p[7]))),
             error = function(e) 1e10)
  }
  e <- gpby_est(fit)
  starts <- list(c(mean(d$y), 0, 0, 0, log(0.3), log(0.3), log(0.05)),
                 c(fit$estimates$beta[1:2], log(e$sd), log(e$ell),
                   log(e$sigma)))
  vals <- vapply(starts, function(p0) {
    stats::optim(p0, nll, method = "BFGS",
                 control = list(reltol = 1e-12, maxit = 2000))$value
  }, 0)
  op <- list(value = min(vals))
  cat("  closed form from the two starts:", format(-vals, digits = 10),
      "\n")
  gap <- -as.numeric(logLik(fit)) - op$value
  ok <- gap < 1e-6 * abs(op$value)
  pass <- pass + ok
  cat(sprintf("ULP k %2d | logLik %.6f | closed %.6f | gap %.3e bound %.3e | %s | conv %d w [%s] | %.2fs\n",
              k, as.numeric(logLik(fit)), -op$value, gap,
              1e-6 * abs(op$value), if (ok) "PASS" else "FAIL",
              fit$opt$convergence, paste(w, collapse = ","), el))
}
cat("ULPSUM", arm, "pass", pass, "of 21\n")
