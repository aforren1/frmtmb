# Reviewer construction 2 (dcert review, 2026-12-09).
# C: the boundary GLMM of dcert-rev-seexpl.R without the separating
#    indicator, default nlminb vs the same run reported with code 9: does
#    a lone convergence code at the maximum keep the boundary message?
# D: a nonlinear alias (a + b) with a random intercept of true variance 0
#    on `a`, vs D0 the same model without the alias: does the nonlinear
#    flat-direction warning remove the boundary message of a parameter it
#    does not name?  20 ulp draws of x each.
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
grab <- function(expr) {
  w <- list(); m <- list()
  v <- withCallingHandlers(expr,
    warning = function(x) { w[[length(w) + 1L]] <<- x; invokeRestart("muffleWarning") },
    message = function(x) { m[[length(m) + 1L]] <<- x; invokeRestart("muffleMessage") })
  list(value = v, w = w, m = m)
}
cls <- function(L) vapply(L, function(x) class(x)[1L], "")
txt <- function(L) vapply(L, function(x) substr(conditionMessage(x), 1, 160), "")
code9 <- function(par, fn, gr, lower, upper, control) {
  o <- stats::nlminb(par, fn, gr, lower = lower, upper = upper,
                     control = list(iter.max = 1000, eval.max = 2000))
  list(par = o$par, objective = o$objective, convergence = 1L,
       message = "function evaluation limit reached without convergence (9)")
}
line <- function(lab, r) {
  f <- r$value
  cat(sprintf("%-28s code=%s obj=%.10g se_explained=%s\n   w=[%s]\n   m=[%s]\n",
              lab, f$opt$convergence, f$opt$objective,
              format(f$cache$se_explained),
              paste(cls(r$w), collapse = ","), paste(cls(r$m), collapse = ",")))
  for (t in txt(r$w)) cat("   W:", t, "\n")
}
set.seed(11)
n <- 300
d <- data.frame(z = rnorm(n), g = factor(sample(1:15, n, TRUE)))
d$y <- rbinom(n, 1, plogis(-0.3 + 0.8 * d$z))
fo <- y ~ z + (1 | g)
line("C default", grab(frm(fo, data = d, family = bernoulli(),
                             control = frmtmb_control(restarts = 0))))
line("C code 9", grab(frm(fo, data = d, family = bernoulli(),
                            control = frmtmb_control(optimizer = code9,
                                                     restarts = 0))))

set.seed(5)
d2 <- data.frame(x = rnorm(200), g = factor(sample(1:12, 200, TRUE)))
d2$y <- 1 + 0.5 * d2$x + rnorm(200, 0, 0.5)
fD <- bf(y ~ a + b + c * x, a ~ 1 + (1 | g), b + c ~ 1, nl = TRUE)
fD0 <- bf(y ~ a + c * x, a ~ 1 + (1 | g), c ~ 1, nl = TRUE)
line("D alias + RE", grab(frm(fD, data = d2)))
line("D0 no alias + RE", grab(frm(fD0, data = d2)))
tabD <- tabD0 <- character(0)
for (k in 1:20) {
  dk <- d2; dk$x <- d2$x * (1 + 2e-15 * k)
  r <- grab(frm(fD, data = dk))
  tabD <- c(tabD, paste0("w=[", paste(cls(r$w), collapse = ","), "] m=[",
                         paste(cls(r$m), collapse = ","), "] lost=",
                         paste(sort(unique(r$value$cache$se_analysis$lost %||% character(0))), collapse = "/")))
  r0 <- grab(frm(fD0, data = dk))
  tabD0 <- c(tabD0, paste0("w=[", paste(cls(r0$w), collapse = ","), "] m=[",
                           paste(cls(r0$m), collapse = ","), "]"))
}
cat("\nD over 20 ulp draws:\n"); print(table(tabD))
cat("\nD0 over 20 ulp draws:\n"); print(table(tabD0))
cat("done\n")
