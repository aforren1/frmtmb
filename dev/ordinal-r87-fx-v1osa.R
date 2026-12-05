# Lane ordinal, fix round 1 (review finding 1): the new crossed-cs()
# tests of test-ordinal-tails.R against the first lane build's one-step
# density. That build is not installed any more, so its one-step code
# is put back into the fixed build's namespace: the sum of each
# category's log probability times its indicator, ord_cum_cat_lp()
# with gap_floor = is.null(cs) (R/families.R of the first lane build).
# Usage: Rscript dev/ordinal-r87-fx-v1osa.R v1|fixed
arm <- commandArgs(TRUE)[1]
.libPaths(c("C:/Users/adf44/source/r/wt-ordinal-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(NOT_CRAN = "true")
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
if (arm == "v1") {
  v1 <- function(ov, eta, tau, q, disc, cs, K1) {
    n <- length(ov$y)
    if (length(eta) < n) eta <- eta + numeric(n)
    if (length(disc) < n) disc <- disc + numeric(n)
    sel <- ns$ord_cat_sel(ov$y, K1 + 1L)
    out <- 0
    for (k in seq_len(K1 + 1L)) {
      out <- out + sel[[k]] *
        ns$ord_cum_cat_lp(k, seq_len(n), eta, tau, cs, q, disc, K1,
                          is.null(cs))
    }
    out * ov$keep
  }
  environment(v1) <- ns
  utils::assignInNamespace("ord_cumulative_osa", v1, ns = "frmtmb")
}
cat("arm:", arm, "lib: frmtmb", find.package("frmtmb"), "\n")
for (desc in c("a crossed cs() category leaves the other rows' one-step density",
               "a cs() fit with two crossed rows keeps its other residuals")) {
  r <- testthat::test_file("tests/testthat/test-ordinal-tails.R",
                           package = "frmtmb",
                           env = testthat::test_env("frmtmb"),
                           desc = desc, reporter = "silent")
  for (t in r) for (e in t$results) {
    if (inherits(e, c("expectation_failure", "expectation_error"))) {
      cat("[fail]", t$test, ":", substr(gsub("\n", " ", conditionMessage(e)),
                                       1, 300), "\n")
    }
  }
  d <- as.data.frame(r)
  cat(sprintf("V1OSA %s [%s] nb=%d failed=%d error=%s\n", arm, desc,
              sum(d$nb), sum(d$failed), any(d$error)))
}
# the second test's data and fit, and how many residuals are lost
set.seed(20261203)
n <- 300
d <- data.frame(x = c(rnorm(n - 6), c(-6, -5, -4, 4, 5, 6)))
u <- rlogis(n) + 0.5 * d$x
d$y <- 1L + (u > -1 + 0.4 * d$x) + (u > 0.3) + (u > 1.5 - 0.4 * d$x)
fit <- suppressWarnings(frm(y ~ cs(x), family = cumulative(), data = d))
r <- suppressWarnings(residuals(fit, type = "osa")[, "Estimate"])
cat(sprintf("V1OSA %s residuals not finite: %d of %d\n", arm,
            sum(!is.finite(r)), length(r)))
