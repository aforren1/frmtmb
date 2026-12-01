# Re-review of lane slopecenter, route (b): at the reported point p*,
# (a) is logLik the user's objective, (b) do H = J^-T Hq J^-1 and
# cov.fixed = J Hq^-1 J' agree with a Richardson Hessian of the user's
# objective at p* (both taken to the pre-fit's coordinates by J), and
# (c) is the user's own gradient at p* (taken by J) small, or does the
# route's J^-T g hide a point that is not stationary on the user's tape?
# Designs: a year slope at three spreads, a correlation near +1 in the
# centered coordinates, a slope sd near 0, two slopes, and models whose
# pre-fit may not be the user's model (me(), mi(), optimizer = "optim").
# Reference maximum: the same model with x standardized (the twin).
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages({library(frmtmb); library(numDeriv)})
ns <- asNamespace("frmtmb")
cat("lib:", find.package("frmtmb"), "\n")
mk <- function(kind, seed, s = 3) {
  set.seed(seed)
  g <- factor(rep(1:24, each = 15))
  n <- length(g)
  z <- rnorm(n); z2 <- rnorm(n)
  b0 <- rnorm(24, 0, 0.6)
  b1 <- switch(kind, cor1 = 0.98 * b0 + rnorm(24, 0, 0.12 * 0.6),
               sd0 = rnorm(24, 0, 0.02), rnorm(24, 0, 0.4))
  d <- data.frame(g = g, x = 2000 + s * z, x2 = 100 + 2 * z2)
  d$y <- 0.5 + b0[g] + (0.3 + b1[g]) * z + 0.2 * z2 * (kind == "two") +
    rnorm(n)
  d$xme <- rnorm(n, 5, 1); d$sdme <- 0.3
  d$y <- d$y + 0.4 * d$xme * (kind == "me")
  d$xmi <- rnorm(n, 5, 1)
  d$y <- d$y + 0.4 * d$xmi * (kind == "mi")
  d$xmi[sample(n, 30)] <- NA
  d
}
cases <- list(
  list("year s3", "year", 1, 3, y ~ 1 + (1 + x | g), list()),
  list("year s0.3", "year", 2, 0.3, y ~ x + (1 + x | g), list()),
  list("year s0.03", "year", 3, 0.03, y ~ x + (1 + x | g), list()),
  list("cor1", "cor1", 4, 3, y ~ 1 + (1 + x | g), list()),
  list("cor1 b", "cor1", 5, 3, y ~ 1 + (1 + x | g), list()),
  list("sd0", "sd0", 6, 3, y ~ 1 + (1 + x | g), list()),
  list("sd0 b", "sd0", 7, 3, y ~ 1 + (1 + x | g), list()),
  list("two", "two", 8, 3, y ~ 1 + (1 + x + x2 | g), list()),
  list("me", "me", 9, 3, y ~ me(xme, sdme) + (1 + x | g), list()),
  list("mi", "mi", 10, 3,
       bf(y ~ mi(xmi) + (1 + x | g)) + bf(xmi | mi() ~ 1) + set_rescor(FALSE),
       list()),
  list("optim", "year", 11, 3, y ~ 1 + (1 + x | g), list(optimizer = "optim"))
)
for (cs in cases) {
  d <- mk(cs[[2]], cs[[3]], cs[[4]])
  dz <- d
  dz$x <- (d$x - mean(d$x)) / sd(d$x)
  dz$x2 <- (d$x2 - mean(d$x2)) / sd(d$x2)
  w <- character(0)
  ctl <- do.call(frmtmb_control, cs[[6]])
  f <- tryCatch(withCallingHandlers(frm(cs[[5]], data = d, control = ctl),
    warning = function(c) { w <<- c(w, conditionMessage(c))
                            invokeRestart("muffleWarning") },
    message = function(c) invokeRestart("muffleMessage")),
    error = function(e) e)
  if (inherits(f, "error")) { cat(cs[[1]], "ERROR", conditionMessage(f), "\n"); next }
  fz <- suppressWarnings(frm(cs[[5]], data = dz, control = ctl))
  llz <- as.numeric(logLik(fz))
  pp <- f$opt$prefit_point
  p <- f$opt$par
  line <- sprintf("%-11s rb %-5s ll - twin %+.2e | logLik + fn(p*) %+.1e | warn %d",
                  cs[[1]], !is.null(pp), as.numeric(logLik(f)) - llz,
                  as.numeric(logLik(f)) + as.numeric(f$obj$fn(p)), length(w))
  if (!is.null(pp)) {
    jj <- ns$prefit_jacobian(f)
    J <- jj$J
    h <- ns$fit_outer_hessian(f)
    Hq <- h$Hq
    Hu <- numDeriv::jacobian(function(q) as.numeric(f$obj$gr(q)), p,
                             method = "Richardson")
    Hu <- (Hu + t(Hu)) / 2
    Hqu <- t(J) %*% Hu %*% J
    # an independent Richardson Hessian of the pre-fit's objective
    Hqp <- numDeriv::jacobian(function(q) as.numeric(pp$obj$gr(q)), pp$pc,
                              method = "Richardson")
    Hqp <- (Hqp + t(Hqp)) / 2
    V <- ns$sdr_of(f)$cov.fixed
    seV <- sqrt(diag(V))
    seP <- sqrt(diag(J %*% solve(Hqp) %*% t(J)))
    seU <- tryCatch(sqrt(diag(J %*% solve(Hqu) %*% t(J))), error = function(e) NA,
                    warning = function(e) NA)
    gu <- drop(t(J) %*% as.numeric(f$obj$gr(p)))
    gl <- drop(t(J) %*% ns$fit_outer_gr(f))
    line <- paste0(line, sprintf(
      " | Hq vs Rich(pre) %.1e | Hq vs Rich(user, by J) %.1e | SE vs Rich(pre) %.1e | SE vs Rich(user) %.1e | |J'g| route %.1e user %.1e | noise %.1e gain %.1e",
      max(abs(Hq - Hqp)) / max(abs(Hqp)), max(abs(Hqu - Hqp)) / max(abs(Hqp)),
      max(abs(seV / seP - 1)), max(abs(seU / seP - 1)),
      max(abs(gl)), max(abs(gu)), pp$noise, pp$gain))
  }
  if (length(w)) line <- paste(line, "|", substr(paste(w, collapse = " || "), 1, 150))
  cat(line, "\n")
}
