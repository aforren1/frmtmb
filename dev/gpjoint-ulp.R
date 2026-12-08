# Lane gpjoint: the new tests' assertions on y * (1 + 2e-15 k), k 0 to 20,
# on one arm. Rows (as tests/testthat/test-gp-by.R and test-gp-profile.R):
#   byiso  bf(y ~ g + gp(x, x2, by = g, iso = FALSE)), "wig", start theta
#          (0, log 0.2, log 10) per level
#   zby    bf(y ~ gp(x2) + gp(x, by = g)), "two"
#   bymix  bf(y ~ g + gp(x, by = g) + gp(x2, k = 10)), "two"
#   refit  bf(y ~ gp(x), sigma ~ z), step 40 1: refit() against a cold fit
# PASS where the default fit is at least the reference less 1e-6 of it.
#   Rscript dev/gpjoint-ulp.R <arm base|lane> [ks]
args <- commandArgs(TRUE)
arm <- args[1]
ks <- if (length(args) > 1) eval(parse(text = args[2])) else 0:20
libs <- switch(arm,
  base = "C:/Users/adf44/source/r/rellib-r27",
  lane = c("C:/Users/adf44/source/r/wt-gpjoint-lib",
           "C:/Users/adf44/source/r/rellib-r27"))
.libPaths(c(libs, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("ARM", arm, "| frmtmb", format(packageVersion("frmtmb")), "at",
    find.package("frmtmb"), "\n")
grid_row <- function(curve) {
  set.seed(91228)
  n <- 80L
  x <- sort(round(stats::runif(n, 0, 10), 4))
  stats::rnorm(n)
  x2 <- round(stats::runif(n, 0, 10), 4)
  g <- factor(sample(c("a", "b"), n, TRUE))
  sample(c("a", "b", "c"), n, TRUE)
  sample(c("a", "b", "c"), n, TRUE, prob = c(0.47, 0.47, 0.06))
  f <- switch(curve, wig = sin(7 * x) + 0.2 * x,
              two = sin(x) + 0.4 * sin(10 * x))
  data.frame(x = x, x2 = x2, g = g, f = f, e = stats::rnorm(n))
}
fitw <- function(expr) {
  w <- character(0)
  f <- withCallingHandlers(expr, warning = function(c) {
    w <<- c(w, class(c)[1]); invokeRestart("muffleWarning")
  }, message = function(c) invokeRestart("muffleMessage"))
  list(ll = as.numeric(logLik(f)), w = paste(unique(w), collapse = ","))
}
cases <- list(
  byiso = list(curve = "wig", amp = 0.3,
               fo = bf(y ~ g + gp(x, x2, by = g, iso = FALSE)),
               th = c(0, log(0.2), log(10), 0, log(0.2), log(10))),
  zby = list(curve = "two", amp = 0.5, fo = bf(y ~ gp(x2) + gp(x, by = g)),
             th = c(0, 0, 0, log(0.2), 0, log(0.2))),
  bymix = list(curve = "two", amp = 0.5,
               fo = bf(y ~ g + gp(x, by = g) + gp(x2, k = 10)),
               th = c(0, log(0.2), 0, log(0.2), 0, log(0.05))))
pass <- list()
for (nm in names(cases)) {
  cs <- cases[[nm]]
  d0 <- grid_row(cs$curve)
  for (k in ks) {
    d <- d0
    d$y <- (d$f + cs$amp * cos(d$x2) + 0.05 * d$e) * (1 + 2e-15 * k)
    a <- fitw(frm(cs$fo, data = d))
    r <- fitw(frm(cs$fo, data = d, start = list(theta = cs$th)))
    ok <- a$ll >= r$ll - 1e-6 * abs(r$ll)
    pass[[nm]] <- c(pass[[nm]], ok)
    cat(sprintf("ULP %s k %d | fit %.8f [%s] | ref %.8f [%s] | %s\n", nm, k,
                a$ll, a$w, r$ll, r$w, if (ok) "PASS" else "FAIL"))
  }
}
fo <- bf(y ~ gp(x), sigma ~ z)
for (k in ks) {
  set.seed(74000 + 1 * 31 + 40)
  x <- sort(round(stats::runif(40, 0, 10), 4))
  d <- data.frame(x = x, z = stats::rnorm(40),
                  y = 2 * (x > 5) - 1 + 0.02 * stats::rnorm(40))
  y2 <- 2 * (x > 5) - 1 + 0.02 * stats::rnorm(40)
  d$y <- d$y * (1 + 2e-15 * k)
  y2 <- y2 * (1 + 2e-15 * k)
  f0 <- frm(fo, data = d, family = gaussian())
  a <- fitw(refit(f0, newresp = y2))
  d$y <- y2
  r <- fitw(frm(fo, data = d, family = gaussian()))
  ok <- a$ll >= r$ll - 1e-6 * abs(r$ll)
  pass$refit <- c(pass$refit, ok)
  cat(sprintf("ULP refit k %d | refit %.8f [%s] | cold %.8f [%s] | %s\n", k,
              a$ll, a$w, r$ll, r$w, if (ok) "PASS" else "FAIL"))
}
for (nm in names(pass)) {
  cat(sprintf("ULPSUM %s %s pass %d of %d\n", arm, nm, sum(pass[[nm]]),
              length(pass[[nm]])))
}
