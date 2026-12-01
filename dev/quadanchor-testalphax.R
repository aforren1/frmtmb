# Lane quadanchor: the assertions of test-quad-escape-record.R's "the
# rule's escape takes alpha off its point on every rounding" on the
# roundings the test does not fit (it fits k = 0 only, the data the
# ubuntu-26.04 runner failed on, for its cost): by default k = 1..20,
# k = 9 among them (0.83.0 stopped on alpha's point there under all three
# local BLAS builds).
#   Rscript dev/quadanchor-testalphax.R <lib|base> [k...]
a <- commandArgs(TRUE)
lib <- "C:/Users/adf44/source/r/wt-quadanchor-lib"
.libPaths(c(if (a[1] == "lib") lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "\n")
ks <- if (length(a) > 1) eval(parse(text = a[2])) else 1:20
allowed <- c("Optimizer did not report convergence",
             "Large maximum absolute gradient at the optimum",
             "quadrature = TRUE did not settle the Gauss-Kronrod rule",
             "ran on to where no Gauss-Kronrod rule can be taped",
             "could not tape the Gauss-Kronrod rule at the estimate",
             "Standard errors are not available for")
sn <- function(n, alpha) {
  dl <- alpha / sqrt(1 + alpha^2)
  dl * (abs(stats::rnorm(n)) - sqrt(2 / pi)) +
    sqrt(1 - dl^2) * stats::rnorm(n)
}
set.seed(1011)
stats::rnorm(60 + 15 + 60)
stats::rnorm(50 + 10)
sn(50, 1.5)
d0 <- data.frame(x = stats::rnorm(80), g = factor(rep(1:16, each = 5)))
d0$y <- 0.5 * d0$x + stats::rnorm(16, 0, 1)[d0$g] + sn(80, 2)
fo <- bf(y ~ x + (1 | g), sigma ~ 1, alpha ~ x)
exact <- function(par, d) {
  b <- par[names(par) == "beta"]
  bd <- par[names(par) == "betad"]
  sdg <- exp(par[names(par) == "theta"][1])
  mu <- b[1] + b[2] * d$x
  al <- bd[2] + bd[3] * d$x
  u <- seq(-12 * sdg, 12 * sdg, length.out = 20001L)
  tot <- 0
  for (g in levels(d$g)) {
    l <- stats::dnorm(u, 0, sdg, log = TRUE)
    for (i in which(d$g == g)) {
      l <- l + RTMBdist::dskewnorm2(d$y[i], mu[i] + u, exp(bd[1]), al[i],
                                    log = TRUE)
    }
    w <- exp(l - max(l))
    tot <- tot + max(l) +
      log((u[2] - u[1]) * (sum(w) - 0.5 * (w[1] + w[length(w)])))
  }
  tot
}
npass <- 0L
for (k in ks) {
  d <- d0
  d$y <- d$y * (1 + 2e-15 * k)
  other <- character()
  fit <- withCallingHandlers(
    frm(fo, family = skew_normal(), data = d, quadrature = TRUE,
        start = list(betad = c(0, 0, 0))),
    warning = function(w) {
      m <- conditionMessage(w)
      if (!any(vapply(allowed, grepl, NA, x = m, fixed = TRUE))) {
        other <<- c(other, substr(m, 1, 80))
      }
      invokeRestart("muffleWarning")
    }, message = function(m) invokeRestart("muffleMessage"))
  esc <- fit$opt[["stationary_escape"]]
  lap <- fit$opt[["stationary_escape_laplace"]]
  al <- fit$estimates$betad[grep("^alpha", names(fit$estimates$betad))]
  lap_fit <- suppressWarnings(frm(fo, family = skew_normal(), data = d,
                                  start = list(betad = c(0, 0, 0))))
  ex <- exact(fit$opt$par, d)
  exl <- exact(lap_fit$opt$par, d)
  ok <- !is.null(lap) && lap[["gain"]] > 0 &&
    (identical(esc, lap) || isTRUE(esc[["gain"]] > 0)) &&
    all(abs(al) > 1) && ex > exl && !length(other)
  npass <- npass + ok
  cat(sprintf("k %2d %s alpha %s exact %.6f laplace %.6f other %s\n", k,
              if (ok) "PASS" else "FAIL",
              paste(format(al, digits = 5), collapse = ","), ex, exl,
              paste(other, collapse = " | ")))
}
cat("PASS", npass, "of", length(ks), "\n")
