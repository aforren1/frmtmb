# Review of lane quadanchor: zero_inflated_asym_laplace() with a random
# effect in mu under quadrature, which the kinked class names by its
# density without a run; and asym_laplace() with the random effect in
# sigma only (no kink in mu), where the class must not appear.
#   Rscript quadanchor-review-zald.R
.libPaths(c("C:/Users/adf44/source/r/wt-quadanchor-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "\n")
run <- function(fo, fam, d) {
  w <- character()
  r <- tryCatch(withCallingHandlers(
    frm(fo, family = fam, data = d, quadrature = TRUE),
    warning = function(x) {
      w <<- c(w, class(x)[1])
      invokeRestart("muffleWarning")
    }, message = function(x) invokeRestart("muffleMessage")),
    error = function(e) e)
  if (inherits(r, "error")) {
    paste("ERROR", paste(class(r)[1:2], collapse = ","),
          substr(conditionMessage(r), 1, 100))
  } else {
    sprintf("FIT ll %.5f code %d warn %s", as.numeric(logLik(r)),
            r$opt$convergence,
            if (length(w)) paste(unique(w), collapse = ",") else "none")
  }
}
for (s in 1:5) {
  set.seed(s)
  d <- data.frame(x = stats::rnorm(80), g = factor(rep(1:20, each = 4)))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(20, 0, 0.7)[as.integer(d$g)] +
    stats::rnorm(80)
  dz <- d
  dz$y[stats::runif(80) < 0.2] <- 0
  cat("seed", s, "zi_ald mu:",
      run(bf(y ~ x + (1 | g)), zero_inflated_asym_laplace(), dz), "\n")
  cat("seed", s, "ald sigma:",
      run(bf(y ~ x, sigma ~ (1 | g)), asym_laplace(), d), "\n")
}
cat("END\n")
