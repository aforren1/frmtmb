# Reviewer, short check: the cost of ordinal cauchit, to test the NEWS
# sentence "about 4.5 times as costly to evaluate". Tape fn + gr and fit
# time, with and without a random intercept, base vs lane.
# Usage: RV_ARM=base|lane Rscript dev/reviews/ordinal-rv-cauchit.R
arm <- Sys.getenv("RV_ARM", "base")
.libPaths(c(if (arm == "lane") "C:/Users/adf44/source/r/rellib-r26" else "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("arm:", arm, "lib: frmtmb", find.package("frmtmb"), "\n")
cat("KT header frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "brms", format(packageVersion("brms")), find.package("brms"), "\n")
set.seed(20261204)
n <- 5000
d <- data.frame(x = rnorm(n), grp = factor(sample(1:100, n, TRUE)))
u <- rcauchy(n) + 0.8 * d$x + rnorm(100, 0, 0.7)[as.integer(d$grp)]
d$y <- 1L + (u > -1.5) + (u > -0.3) + (u > 0.8) + (u > 2)
cases <- list(
  "cumulative cauchit fixed" = list(y ~ x, quote(cumulative("cauchit"))),
  "cumulative cauchit (1|grp)" = list(y ~ x + (1 | grp), quote(cumulative("cauchit"))),
  "sratio cauchit (1|grp)" = list(y ~ x + (1 | grp), quote(sratio("cauchit"))),
  "acat cauchit (1|grp)" = list(y ~ x + (1 | grp), quote(acat("cauchit")))
)
for (nm in names(cases)) {
  cc <- cases[[nm]]
  fam <- eval(cc[[2]])
  o <- suppressWarnings(suppressMessages(
    frm(cc[[1]], data = d, family = fam, dry_run = "objective")))
  p <- o$obj$par
  te <- min(vapply(1:3, function(r) system.time(for (i in 1:20) {
    o$obj$fn(p)
    o$obj$gr(p)
  })[["elapsed"]] / 20, 0))
  tf <- numeric(2)
  ll <- NA
  for (r in 1:2) {
    tf[r] <- system.time(fit <- suppressWarnings(suppressMessages(
      frm(cc[[1]], data = d, family = fam))))[["elapsed"]]
    ll <- as.numeric(logLik(fit))
  }
  cat(sprintf("CAUCHIT %-28s fn+gr %.4f s  fit min %.2f s (%s)  logLik %.10f\n",
              nm, te, min(tf), paste(sprintf("%.2f", tf), collapse = ","), ll))
}
cat("DONE cauchit", arm, "\n")
