# Lane sedrop: two pre-existing cases the review found, on the
# d-sep-linear-prior data (seed 801, y = z > 0, 100 rows).
#   Rscript dev/sedrop-gamma.R before|after
# A. gamma(0.5, 1) on the slope: the density is infinite at 0, so the
#    penalized objective is unbounded as the slope nears 0; where does
#    the fit stop, what does it say, and what is the objective there?
# B. uniform(-5, 5) on the slope against a flat prior with lb = -5,
#    ub = 5: the same objective, two verdicts.
arm <- commandArgs(TRUE)[1]
libs <- c("C:/Users/adf44/source/r/rellib-r29",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (identical(arm, "after")) libs <- c("C:/Users/adf44/source/r/wt-sedrop-lib", libs)
.libPaths(libs)
suppressMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
grab <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, class(x)[1L]); invokeRestart("muffleWarning")
  }, message = function(x) invokeRestart("muffleMessage"))
  list(value = v, w = w)
}
set.seed(801)
x <- runif(100, 0, 4)
d <- data.frame(y = as.integer(x > 2), z = x - 2)
r <- grab(frm(bf(y ~ z), data = d, family = bernoulli(),
              prior = set_prior("gamma(0.5, 1)", class = "b")))
f <- r$value
cat("A gamma(0.5, 1): conv", f$opt$convergence, " warnings [",
    paste(r$w, collapse = ","), "]\n")
print(fixef(f)[, c("Estimate", "Est.Error")])
p <- f$opt$par
cat(sprintf("  objective (negative log posterior) at the fit: %.6f\n",
            f$obj$fn(p)))
# toward slope 0 with the intercept re-fitted at each slope
for (b in c(1, 1e-2, 1e-4, 1e-8, 1e-16, 1e-64)) {
  g <- function(b0) f$obj$fn(c(b0, b))
  o <- optimize(g, c(-10, 10))
  cat(sprintf("  slope %-6g best objective %.6f\n", b, o$objective))
}
r <- grab(frm(bf(y ~ z), data = d, family = bernoulli(),
              prior = set_prior("gamma(2, 1)", class = "b")))
f <- r$value
cat("A2 gamma(2, 1): conv", f$opt$convergence, " warnings [",
    paste(r$w, collapse = ","), "] objective",
    format(f$opt$objective, digits = 10), "\n")
print(fixef(f)[, c("Estimate", "Est.Error")])
for (lab in c("uniform(-5, 5)", "flat, lb = -5, ub = 5")) {
  pr <- if (lab == "uniform(-5, 5)") {
    set_prior("uniform(-5, 5)", class = "b")
  } else set_prior("", class = "b", lb = -5, ub = 5)
  r <- grab(frm(bf(y ~ z), data = d, family = bernoulli(), prior = pr))
  fe <- fixef(r$value)
  cat(sprintf("B %-22s conv %d est %s se %s objective %.9f warnings [%s]\n",
              lab, r$value$opt$convergence,
              paste(format(fe[, "Estimate"], digits = 7), collapse = ","),
              paste(format(fe[, "Est.Error"], digits = 7), collapse = ","),
              r$value$opt$objective, paste(r$w, collapse = ",")))
}
