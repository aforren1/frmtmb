# Review of lane gpby: the exact-form assertion of the gated test "a gp(by =
# ) term's field adds to the gp() terms beside it" under y * (1 + 2e-15 k),
# k 0 to 20, lane build, brms 2.24.0. Per k: the fit's logLik, warnings,
# and max |frmtmb - brms| / max |brms| against the test's bound 1e-6.
#   Rscript dev/reviews/gpby-rv-ulp1979.R
.libPaths(c("C:/Users/adf44/source/r/wt-gpby-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(R_MAKEVARS_USER = "C:/Users/adf44/Documents/.R/Makevars.win",
           FRMTMB_STAN_CACHE = normalizePath("dev/stan-cache"))
suppressMessages({library(testthat); library(frmtmb)})
cat("frmtmb", format(packageVersion("frmtmb")), "at", find.package("frmtmb"),
    "| brms", format(packageVersion("brms")), "\n")
tenv <- testthat::test_env("frmtmb")
for (h in c("helper-brms.R", "helper-brms-methods.R", "helper-warnings.R")) {
  sys.source(file.path("tests/testthat", h), envir = tenv)
}
# the test's data, in the test's order
set.seed(19790)
n <- 90
d <- data.frame(x = stats::runif(n, 0, 10), z = stats::runif(n, 0, 10),
                g = factor(rep(c("a", "b", "c"), length.out = n)))
d$y <- 1 + sin(d$x) * c(1, -1, 0.5)[d$g] + 0.8 * cos(d$z) +
  stats::rnorm(n, 0, 0.3)
de <- data.frame(x = sample(seq(0, 10, by = 1.25), n, TRUE),
                 z = sample(seq(0.5, 9.5, by = 1.5), n, TRUE),
                 g = factor(rep(c("a", "b", "c"), length.out = n)))
de$y <- 1 + sin(2.5 * de$x) * c(1, -1, 0.5)[de$g] +
  0.8 * cos(2.5 * de$z) + stats::rnorm(n, 0, 0.3)
fo <- y ~ gp(z) + gp(x, by = g)
y0 <- de$y
worst <- 0
for (k in 0:20) {
  de$y <- y0 * (1 + 2e-15 * k)
  w <- character(0)
  fit <- withCallingHandlers(tenv$allow_gp_basis(frm(bf(fo), data = de)),
    warning = function(c) {
      w <<- c(w, class(c)[1]); invokeRestart("muffleWarning")
    })
  bb <- tryCatch(suppressMessages(suppressWarnings(
    tenv$brms_fixed_fit(brms::bf(fo), gaussian(), de, fit))), error = function(e) e)
  if (inherits(bb, "error")) {
    cat(sprintf("ULP k %2d | ll %.8f | w [%s] | brms ERROR %s\n", k,
                as.numeric(logLik(fit)), paste(unique(w), collapse = ","),
                conditionMessage(bb)))
    next
  }
  ours <- as.numeric(frm_linpred(fit))
  theirs <- brms::posterior_epred(bb)[1L, ]
  r <- max(abs(ours - theirs)) / max(abs(theirs))
  worst <- max(worst, r)
  cat(sprintf("ULP k %2d | ll %.8f conv %d | w [%s] | rel %.3e %s | theta %s\n",
              k, as.numeric(logLik(fit)), fit$opt$convergence,
              paste(unique(w), collapse = ","), r,
              if (r < 1e-6) "pass" else "FAIL",
              paste(sprintf("%.3f", fit$estimates$theta), collapse = " ")))
  flush.console()
}
cat(sprintf("ULP1979 worst %.3e\n", worst))
cat("ULP1979 DONE\n")
