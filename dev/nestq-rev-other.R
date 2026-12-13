# Reviewer of lane nestq: fits on routes other than the nested
# skew-normal case, on one build (argument "lane" or "base"). Prints the
# objective to 12 digits, the estimates, the code, the warnings and the
# time (best of two for the cheap fits). Compare the two logs.
arg <- commandArgs(trailingOnly = TRUE)[1]
.libPaths(c(if (identical(arg, "lane")) "C:/Users/adf44/source/r/wt-nestq-lib",
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
source("dev/nestq-rev-common.R")
d <- sim(20261209L)
set.seed(7)
d$cnt <- rpois(nrow(d), exp(0.3 + 0.4 * d$x + rnorm(12, 0, 0.5)[d$ga] +
                                rnorm(24, 0, 0.4)[interaction(d$ga, d$gb, drop = TRUE)]))
f1 <- bf(y ~ x + (1 | ga))
st1 <- unclass(par_template(f1, data = d, family = skew_normal()))
for (cp in names(st1)) {
  if (!is.null(names(st1[[cp]]))) st1[[cp]][grepl("alpha", names(st1[[cp]]))] <- 0
}
cases <- list(
  sn_oneblock_quad_alpha0 = list(form = f1, fam = skew_normal(), q = TRUE, st = st1, rep = 1),
  sn_oneblock_quad_default = list(form = f1, fam = skew_normal(), q = TRUE, st = NULL, rep = 1),
  pois_oneblock_quad = list(form = bf(cnt ~ x + (1 | ga)), fam = poisson(), q = TRUE, st = NULL, rep = 2),
  sn_nested_laplace_alpha0 = list(form = fo, fam = skew_normal(), q = FALSE, st = start0(d), rep = 2),
  gauss_nested_laplace = list(form = fo, fam = gaussian(), q = FALSE, st = NULL, rep = 2),
  gauss_nested_quad = list(form = fo, fam = gaussian(), q = TRUE, st = NULL, rep = 1),
  pois_nested_quad = list(form = bf(cnt ~ x + (1 | ga / gb)), fam = poisson(), q = TRUE, st = NULL, rep = 1)
)
for (nm in names(cases)) {
  cs <- cases[[nm]]
  secs <- numeric(0)
  for (i in seq_len(cs$rep)) {
    r <- fit_w(d, cs$st, quadrature = cs$q, fam = cs$fam, form = cs$form)
    secs <- c(secs, r$sec)
  }
  f <- r$fit
  cat(sprintf("\n%s: objective %.12f code %d sec %.2f nested %s\n", nm,
              f$opt$objective, f$opt$convergence, min(secs), !is.null(f$quad_nested)))
  cat("  par:", paste(sprintf("%.10g", f$opt$par), collapse = " "), "\n")
  if (!is.null(f$quad_nested)) {
    cat("  rounds", f$quad_nested$rounds, "settled", f$quad_nested$settled, "\n")
  }
  for (w in r$warn) cat("  warning", substr(w, 1, 150), "\n")
}
cat("done\n")
