# Lane ordbeta, probe 9: the ordbeta rows brms 2.24.0 added to
# tests/testthat/tests.families.R, run on frmtmb's ordbeta().
# Output: dev/ordbeta-out/probe9.txt
.libPaths(c("C:/Users/adf44/source/r/wt-ordbeta-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
library(testthat)
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
row <- function(label, expr) {
  r <- tryCatch({
    force(expr)
    "pass"
  }, expectation_failure = function(e) paste("FAIL:", conditionMessage(e)),
  error = function(e) paste("ERROR:", conditionMessage(e)))
  cat(sprintf("%-40s %s\n", label, gsub("\n", " ", r)))
}
row("ordbeta()$link", expect_equal(ordbeta()$link, "logit"))
row("ordbeta('logit')$link", expect_equal(ordbeta("logit")$link, "logit"))
row("ordbeta('probit')$link", expect_equal(ordbeta("probit")$link, "probit"))
row("ordbeta('1/mu') error", expect_error(ordbeta("1/mu"), "ordbeta"))
row("link_phi log", expect_equal(ordbeta(link_phi = "log")$link_phi, "log"))
row("print", expect_output(print(ordbeta()),
                           "Family: ordbeta \nLink function: logit"))
row("$closed", expect_equal(ordbeta()$closed, rep(TRUE, 2)))
row("$ybounds", expect_equal(ordbeta()$ybounds, c(0, 1)))
row("$type real", expect_equal(ordbeta()$type, "real"))
row("$dpars", expect_identical(ordbeta()$dpars,
                               c("mu", "phi", "xi", "kappa")))
row("$include", expect_equal(ordbeta()$include, "fun_ordbeta.stan"))
cat("DONE\n")
