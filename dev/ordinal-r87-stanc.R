# Lane ordinal, round of 2026-12-03: which brms programs stanc accepts,
# under brms 2.23.0 and brms 2.24.0 (#1962 softit and nonlinear cauchit,
# #1952 logit hurdle_cumulative with disc or cs()). stanc only: it parses
# and type-checks the program without a C++ compile.
#
# Usage: ORD_BRMS=223|224 Rscript dev/ordinal-r87-stanc.R
which_brms <- Sys.getenv("ORD_BRMS", "224")
.libPaths(c(if (which_brms == "224") "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(brms))
cat("brms", format(packageVersion("brms")), find.package("brms"), "\n")

set.seed(20261203)
n <- 120
d <- data.frame(x = rnorm(n), z = rnorm(n))
u <- stats::rlogis(n) + 0.8 * d$x
d$y <- 1L + (u > -1) + (u > 0.3) + (u > 1.5)
d$yh <- ifelse(runif(n) < 0.3, 0L, d$y)
d$yb <- rbinom(n, 1, 0.5)
nl <- bf(y ~ b1 * x, b1 ~ 1, nl = TRUE)
nlh <- bf(yh ~ b1 * x, b1 ~ 1, nl = TRUE)
cases <- list(
  bernoulli_softit = list(bf(yb ~ x), bernoulli("softit")),
  cumulative_softit = list(bf(y ~ x), cumulative("softit")),
  acat_softit = list(bf(y ~ x), acat("softit")),
  hurdle_cumulative_softit = list(bf(yh ~ x), hurdle_cumulative("softit")),
  nl_cumulative_cauchit = list(nl, cumulative("cauchit")),
  nl_hurdle_cumulative_cauchit = list(nlh, hurdle_cumulative("cauchit")),
  nl_acat_cauchit = list(nl, acat("cauchit")),
  nl_sratio_cauchit = list(nl, sratio("cauchit")),
  nl_cratio_cauchit = list(nl, cratio("cauchit")),
  cumulative_cauchit = list(bf(y ~ x), cumulative("cauchit")),
  hurdle_logit_disc = list(bf(yh ~ x, disc ~ 0 + z),
                           hurdle_cumulative("logit")),
  hurdle_logit_cs = list(bf(yh ~ cs(x)), hurdle_cumulative("logit")),
  cumulative_logit_stz = list(bf(y ~ x),
                              cumulative("logit", threshold = "sum_to_zero"))
)
for (nm in names(cases)) {
  cs <- cases[[nm]]
  code <- tryCatch(stancode(cs[[1]], data = d, family = cs[[2]]),
                   error = function(e) e)
  if (inherits(code, "error")) {
    cat(sprintf("%-30s stancode ERROR %s\n", nm, conditionMessage(code)))
    next
  }
  res <- tryCatch({
    rstan::stanc(model_code = as.character(code), verbose = FALSE)
    "OK"
  }, error = function(e) paste("STANC ERROR", gsub("\n", " ",
                                                   conditionMessage(e))))
  cat(sprintf("%-30s %s\n", nm, substr(res, 1, 300)))
  # the hurdle's top-category test, which #1952 changed
  if (grepl("hurdle_logit", nm)) {
    m <- regmatches(code, gregexpr("y == nthres \\+ [0-9]", code))[[1]]
    cat(sprintf("%-30s top-category tests: %s\n", "",
                paste(unique(m), collapse = ", ")))
  }
}
cat("STANC DONE", which_brms, "\n")
