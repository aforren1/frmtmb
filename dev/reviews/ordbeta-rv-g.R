# Review of lane ordbeta, probe G: frmtmb's default_prior(route = "sample")
# against brms 2.24.0 on ordbeta cases the lane's test does not cover.
# Output: dev/reviews/ordbeta-rv-out/g.txt
.libPaths(c("C:/Users/adf44/source/r/wt-ordbeta-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb); library(frmtmb.sample)})
cat("lib:", find.package("frmtmb.sample"), "brms", format(packageVersion("brms")), "\n")
src <- readLines("C:/Users/adf44/source/r/frmtmb-wt-ordbeta/extensions/frmtmb.sample/tests/testthat/test-default-priors-dpar.R")
s <- grep("^dpd_mismatch <- ", src); e <- grep("^dpd_data <- ", src) - 1
eval(parse(text = src[s:e]))
set.seed(1)
d <- data.frame(x = rnorm(200), g = factor(rep(1:10, 20)))
d$y <- c(0, 1, 0, 1, runif(196))
cases <- list(
  list(c("y ~ x", "kappa ~ x"), list(link_kappa = "softplus")),
  list(c("y ~ x"), list(link_kappa = "identity", link_xi = "log1p")),
  list(c("y ~ x", "xi ~ 0 + x"), list()),
  list(c("y ~ x", "kappa ~ 1 + (1 | g)", "xi ~ x"), list(link = "probit")),
  list(c("y ~ x", "phi ~ x", "kappa ~ x"), list(link_kappa = "identity")))
for (cs in cases) {
  r <- dpd_mismatch(cs[[1]], d, do.call(brms::ordbeta, cs[[2]]),
                    do.call(frmtmb::ordbeta, cs[[2]]))
  cat(paste(cs[[1]], collapse = ", "), "|", paste(names(cs[[2]]), unlist(cs[[2]]), collapse = " "),
      ": mismatches", length(r), if (length(r)) paste(r, collapse = "; "), "\n")
}
cat("DONE\n")
