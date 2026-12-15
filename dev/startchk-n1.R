# Lane startchk: is the boundary test forced? Runs "a higher refit on a
# boundary is reported, with or without SEs" from test-cert-starts.R
# twice: with install15's irregular rule (it read pdHess) mocked back in,
# where it must fail, and with the rule as installed, where it must pass.
#   bash dev/fitcorpus/rscript.sh dev/startchk-n1.R
.libPaths(c("C:/Users/adf44/source/r/wt-startchk-lib", "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true")
suppressPackageStartupMessages({ library(testthat); library(frmtmb) })
cat("RTMB", as.character(packageVersion("RTMB")), "frmtmb",
    as.character(packageVersion("frmtmb")), "\n")
src <- readLines("tests/testthat/test-cert-starts.R")
s <- grep("^test_that\\(\"a higher refit on a boundary", src)
e <- s - 1L + which(grepl("^\\}\\)", src[s:length(src)]))[1]
dir <- tempfile("n1")
dir.create(dir)
file.copy(list.files("tests/testthat", "^helper", full.names = TRUE), dir)
writeLines(src[s:e], file.path(dir, "test-n1.R"))
old_rule <- function(fb) {
  cache <- fb$cache
  cc <- if (is.environment(cache)) cache$conv_classes else NULL
  out <- character(0)
  if (any(cc %in% c("code", "gradient", "gradient_nonfinite"))) {
    out <- c(out, "it did not converge")
  }
  sdr <- if (is.environment(cache)) cache$sdr
  if (isFALSE(sdr$pdHess)) out <- c(out, "its Hessian is not positive definite")
  lap <- "laplace_sawtooth" %in% cc ||
    !is.null(tryCatch(frmtmb:::gp_laplace_message(fb), error = function(e) NULL))
  if (lap) out <- c(out, "the Laplace approximation does not hold there")
  out
}
run <- function(lab) {
  r <- as.data.frame(test_dir(dir, package = "frmtmb", load_package = "installed",
                              reporter = "silent", stop_on_failure = FALSE))
  cat(sprintf("%s: expectations %d, failed %d, warnings %d\n", lab,
              sum(r$nb), sum(r$failed), sum(r$warning)))
}
with_mocked_bindings(run("install15 rule (pdHess read)"),
                     cert_starts_irregular = old_rule, .package = "frmtmb")
run("installed rule")
cat("N1 DONE\n")
