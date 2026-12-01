# rel085 key-table copy (lane slopecenter) of dev/reviews/slopecenter-rr3-acc.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - setwd(): frmtmb-wt-slopecenter -> frmtmb-wt-rel085
#   - .libPaths: c(rellib-r24, user lib) (was wt-slopecenter-lib, rellib-r23, user lib)
#   - added one cat("lib: frmtmb <version> from <library>") line (output only)
# ----- original script follows -----
# Third re-review of lane slopecenter (fix round 3): accuracy and
# warnings, against the twin on the standardized column, on
#  A (F3) designs whose centered Hessian may fail the eigenvalue gate
#    (slope sd near 0, correlation near 1 in centered coordinates, two
#    slopes, the quadratic in a year), with route (b) as built and off;
#  B (F5) priors that the map carries exactly: on the slope's
#    coefficient, normal(0, tau) against the twin's normal(0, tau sx), and
#    on the slope's sd, student_t(3, 0, sig) against sig sx, wide to
#    tight;
#  C REML (the lossy warning's remaining scope): fitted(), vcov() and
#    hypothesis() against the twin under REML, and which reader warns.
# Usage: Rscript slopecenter-rr3-acc.R <A|B|C>
part <- commandArgs(TRUE)[1]
setwd("C:/Users/adf44/source/r/frmtmb-wt-rel085")
.libPaths(c("C:/Users/adf44/source/r/rellib-r24",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", find.package("frmtmb"), "part", part, "\n")
cat("lib: frmtmb", format(packageVersion("frmtmb")), "from", dirname(find.package("frmtmb")), "\n")
rel <- function(a, b) max(abs(a - b) / abs(b))
quiet <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(tryCatch(expr, error = function(e) e),
    warning = function(c) { w <<- c(w, conditionMessage(c))
                            invokeRestart("muffleWarning") },
    message = function(c) invokeRestart("muffleMessage"))
  list(v = v, w = w)
}
num <- function(r) if (inherits(r$v, "error")) NA_real_ else as.numeric(r$v)
lossy <- function(...) any(grepl("joint covariance of this fit", unlist(list(...))))
swap <- function(name, value) {
  old <- get(name, envir = ns)
  unlockBinding(name, ns); assign(name, value, envir = ns); lockBinding(name, ns)
  old
}
mk <- function(kind, seed, s) {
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
  d
}
std <- function(d) {
  d$x <- (d$x - mean(d$x)) / sd(d$x)
  d$x2 <- (d$x2 - mean(d$x2)) / sd(d$x2)
  d
}
if (part == "A") {
  cases <- list(
    list("sd0", 1, 1, y ~ 1 + (1 + x | g)), list("sd0", 2, 0.3, y ~ 1 + (1 + x | g)),
    list("cor1", 3, 1, y ~ 1 + (1 + x | g)), list("cor1", 4, 3, y ~ 1 + (1 + x | g)),
    list("two", 5, 1, y ~ 1 + (1 + x + x2 | g)),
    list("two", 6, 0.3, y ~ 1 + (1 + x + x2 | g)),
    list("quad", 7, 3, y ~ x + I(x^2) + (1 + x | g)),
    list("quad", 8, 3, y ~ x + I(x^2) + (1 + x | g)),
    list("quad", 9, 3, y ~ x + I(x^2) + (1 + x | g)))
  for (rb in c("built", "norb")) {
    old <- if (rb == "norb") swap("autoscale_route_b", function(...) NULL)
    for (cs in cases) {
      d <- mk(cs[[1]], cs[[2]], cs[[3]])
      dz <- std(d)
      fr <- quiet(frm(cs[[4]], data = d))
      f <- fr$v
      fz <- suppressWarnings(frm(cs[[4]], data = dz))
      h <- ns$fit_outer_hessian(f)
      fe <- quiet(rel(fitted(f)[, "Est.Error"], fitted(fz)[, "Est.Error"]))
      cat(sprintf("%-5s %-5s seed %d s %-4g rb %-5s centered Hessian %-5s ll-twin %+.1e | fitted SE %.1e | fit warn %d, fitted warn %d %s\n",
                  rb, cs[[1]], cs[[2]], cs[[3]], !is.null(f$opt$prefit_point),
                  isTRUE(h$centered), as.numeric(logLik(f)) - as.numeric(logLik(fz)),
                  num(fe), length(fr$w), length(fe$w),
                  substr(paste(c(fr$w, fe$w), collapse = " || "), 1, 110)))
    }
    if (!is.null(old)) swap("autoscale_route_b", old)
  }
}
if (part == "B") {
  pri <- list(
    list("b", 100), list("b", 0.1), list("b", 0.01),
    list("sd", 1), list("sd", 0.05), list("sd", 0.005))
  for (s in c(3, 0.3, 0.03)) for (pp in pri) {
    d <- mk("year", 11, s)
    sx <- sd(d$x)
    dz <- std(d)
    mkp <- function(scale) if (pp[[1]] == "b") {
      set_prior(sprintf("normal(0, %.10g)", scale), class = "b", coef = "x")
    } else {
      set_prior(sprintf("student_t(3, 0, %.10g)", scale), class = "sd",
                group = "g", coef = "x")
    }
    fr <- quiet(frm(y ~ x + (1 + x | g), data = d, prior = mkp(pp[[2]])))
    f <- fr$v
    if (inherits(f, "error")) { cat(pp[[1]], pp[[2]], "ERROR", conditionMessage(f), "\n"); next }
    fz <- suppressWarnings(frm(y ~ x + (1 + x | g), data = dz,
                               prior = mkp(pp[[2]] * sx)))
    fe <- quiet(rel(fitted(f)[, "Est.Error"], fitted(fz)[, "Est.Error"]))
    ve <- quiet(rel(fixef(f)["x", "Est.Error"] * sx, fixef(fz)["x", "Est.Error"]))
    cat(sprintf("s %-4g prior %-2s %-6g rb %-5s centered tape %-5s ll-twin %+.1e x-twin %+.1e | fitted SE %.1e | fixef(x) SE %.1e | warn fit %d fitted %d lossy %s %s\n",
                s, pp[[1]], pp[[2]], !is.null(f$opt$prefit_point),
                !is.null(ns$centered_tape(f)),
                as.numeric(logLik(f)) - as.numeric(logLik(fz)),
                fixef(f)["x", "Estimate"] * sx - fixef(fz)["x", "Estimate"],
                num(fe), num(ve), length(fr$w), length(fe$w),
                lossy(fe$w, ve$w), substr(paste(c(fr$w, fe$w), collapse = " || "), 1, 90)))
  }
}
if (part == "C") {
  for (s in c(300, 30, 3, 0.3, 0.03)) for (seed in c(11, 12)) {
    d <- mk("year", seed, s)
    sx <- sd(d$x)
    dz <- std(d)
    fr <- quiet(frm(y ~ x + (1 + x | g), data = d, REML = TRUE))
    f <- fr$v
    fz <- suppressWarnings(frm(y ~ x + (1 + x | g), data = dz, REML = TRUE))
    # each reader in a fresh copy of the fit's cache order: vcov first
    ve <- quiet(rel(sqrt(diag(vcov(f)))[2] * sx, sqrt(diag(vcov(fz)))[2]))
    hy <- quiet(rel(hypothesis(f, "x > 0")$hypothesis$Est.Error * sx,
                    hypothesis(fz, "x > 0")$hypothesis$Est.Error))
    fe <- quiet(rel(fitted(f)[, "Est.Error"], fitted(fz)[, "Est.Error"]))
    cat(sprintf("REML s %-4g seed %d ratio %.0f | vcov(x) SE %.1e lossy %-5s | hypothesis SE %.1e lossy %-5s | fitted SE %.1e lossy %-5s | fit warn %d\n",
                s, seed, sqrt(mean(d$x^2)) / sx, num(ve), lossy(ve$w),
                num(hy), lossy(hy$w), num(fe), lossy(fe$w), length(fr$w)))
  }
}
