# Lane sedrop: the separation verdict under priors, one draw each.
#   Rscript dev/sedrop-probe1.R before|after
arm <- commandArgs(TRUE)[1]
libs <- c("C:/Users/adf44/source/r/rellib-r29",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (identical(arm, "after")) libs <- c("C:/Users/adf44/source/r/wt-sedrop-lib", libs)
.libPaths(libs)
suppressMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
set.seed(801)
x <- runif(100, 0, 4)
d <- data.frame(x = x, y = as.integer(x > 2), z = x - 2, w = rnorm(100))
run <- function(lab, expr) {
  cls <- character(0)
  f <- withCallingHandlers(expr, warning = function(w) {
    cls <<- c(cls, class(w)[1]); invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
  se <- suppressWarnings(sqrt(diag(vcov(f))))
  cat(sprintf("%-28s conv=%d est=%s se=%s warn=[%s]\n", lab,
              f$opt$convergence, paste(format(f$opt$par, digits = 6), collapse = ","),
              paste(format(se, digits = 4), collapse = ","),
              paste(cls, collapse = ",")))
  invisible(f)
}
run("normal(0,2) on b", frm(bf(y ~ z), data = d, family = bernoulli(),
    prior = prior(normal(0, 2), class = "b")))
run("no prior", frm(bf(y ~ z), data = d, family = bernoulli()))
run("b + Intercept priors", frm(bf(y ~ z), data = d, family = bernoulli(),
    prior = prior(normal(0, 2), class = "b") +
      prior(normal(0, 5), class = "Intercept")))
run("Intercept prior only, y~x", frm(bf(y ~ x), data = d, family = bernoulli(),
    prior = prior(normal(0, 5), class = "Intercept")))
run("prior on w only, y~z+w", frm(bf(y ~ z + w), data = d, family = bernoulli(),
    prior = prior(normal(0, 2), class = "b", coef = "w")))
run("cauchy(0,1) on b", frm(bf(y ~ z), data = d, family = bernoulli(),
    prior = prior(cauchy(0, 1), class = "b")))
run("student_t(3,0,10) on b", frm(bf(y ~ z), data = d, family = bernoulli(),
    prior = prior(student_t(3, 0, 10), class = "b")))
