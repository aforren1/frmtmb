# Semantic step 2, follow-up: why the normal(0, 1e7) fit of
# dev/rel089-ms2-sepheld.R stops at code 1 and reads "undetermined"
# alone. Prints the certificate's evidence and the cache flags that
# check_convergence() leaves, for draws 0..4 at 1e5 and 1e7.
#   Rscript dev/rel089-ms2b-why.R <libs separated by ;>
a <- commandArgs(TRUE)
.libPaths(c(strsplit(a[1], ";", fixed = TRUE)[[1L]],
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", find.package("frmtmb"), " frmtmb", format(packageVersion("frmtmb")),
    " brms", format(packageVersion("brms")), "\n")
sepp_data <- function(k) {
  set.seed(801)
  x <- runif(100, 0, 4)
  d <- data.frame(x = x, y = as.integer(x > 2), z = x - 2)
  d$z <- d$z * (1 + 2e-15 * k)
  d$x <- d$x * (1 + 2e-15 * k)
  d
}
for (s in c(1e5, 1e7)) {
  pr <- set_prior(sprintf("normal(0, %g)", s), class = "b")
  for (k in 0:4) {
    f <- suppressWarnings(frm(bf(y ~ z), data = sepp_data(k),
                              family = bernoulli(), prior = pr))
    ev <- f$cert$evidence
    cat(sprintf(paste0("s=%g k=%d code=%d msg=%s z=%.3f obj=%.10f ",
                       "boundary_stop=%s conv_room=%s grad=%s level=%s ",
                       "checks=%s conv_classes=%s\n"),
                s, k, f$opt$convergence, f$opt$message,
                f$opt$par[2L], f$opt$objective,
                format(f$cache$se_boundary_stop), format(f$cache$conv_room),
                format(f$cache$conv_grad), f$cert$level,
                paste(f$cert$scope$checks, collapse = ","),
                paste(f$cache$conv_classes, collapse = ",")))
    str(ev[c("code", "grad", "proj", "newton_gain", "at_max")])
  }
}
cat("MS2B DONE\n")
