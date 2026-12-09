# Reviewer (dcert review): does the package check "no separation" for the
# T1 families other than binomial/bernoulli?  Quasi-complete separation in
# cumulative, categorical and poisson; which conditions fire.  20 ulp
# draws of a covariate each.
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
grab <- function(expr) {
  w <- list(); m <- list()
  v <- withCallingHandlers(tryCatch(expr, error = function(e) e),
    warning = function(x) { w[[length(w) + 1L]] <<- x; invokeRestart("muffleWarning") },
    message = function(x) { m[[length(m) + 1L]] <<- x; invokeRestart("muffleMessage") })
  list(value = v, w = w, m = m)
}
cls <- function(L) vapply(L, function(x) class(x)[1L], "")
set.seed(3)
n <- 200
d <- data.frame(z = rnorm(n), s = rbinom(n, 1, 0.3))
# cumulative: every s = 1 row in the top category
lat <- 0.7 * d$z + rlogis(n)
d$yo <- factor(cut(lat, c(-Inf, -1, 0, 1, Inf), labels = FALSE), ordered = TRUE)
d$yo[d$s == 1] <- 4
# categorical: every s = 1 row in category "c"
d$yc <- factor(sample(c("a", "b", "c"), n, TRUE))
d$yc[d$s == 1] <- "c"
# poisson: every s = 1 row a zero
d$yp <- rpois(n, exp(0.5 + 0.3 * d$z)); d$yp[d$s == 1] <- 0L
cases <- list(
  cumulative = list(f = yo ~ s + z, fam = cumulative()),
  categorical = list(f = yc ~ s + z, fam = categorical()),
  poisson = list(f = yp ~ s + z, fam = poisson()))
for (nm in names(cases)) {
  cs <- cases[[nm]]
  tab <- character(0); est <- numeric(0)
  for (k in 1:1) {
    dk <- d; dk$z <- d$z * (1 + 2e-15 * k)
    r <- grab(frm(cs$f, data = dk, family = cs$fam))
    if (inherits(r$value, "error")) { tab <- c(tab, paste("error:", conditionMessage(r$value))); next }
    b <- r$value$opt$par
    est <- c(est, max(abs(b)))
    se <- tryCatch(suppressWarnings(sqrt(diag(as.matrix(vcov(r$value))))), error = function(e) NA)
    for (x in r$w) cat("  W:", conditionMessage(x), "
"); tab <- c(tab, paste0("code=", r$value$opt$convergence,
                         " w=[", paste(cls(r$w), collapse = ","), "]",
                         " m=[", paste(cls(r$m), collapse = ","), "]",
                         " nonfinite_se=", sum(!is.finite(se))))
  }
  cat("\n==", nm, "  max|par| range:", format(range(est), digits = 4), "\n")
  print(table(tab))
}
cat("done\n")
