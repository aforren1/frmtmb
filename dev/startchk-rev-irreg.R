# Reviewer (re-review, M1): can the "irregular" rule discard a refit at a
# truly higher maximum? sin(b x) + a, a ~ (1 | g), from b = 3 (a lower
# basin). With sd_g = 0 in truth the higher maximum is on the boundary
# (sd at 0), where the Hessian need not be positive definite; with
# sd_g = 0.5 it is interior. Also a fixed-effect alias (x2 = x1) beside
# the body: a flat direction at every maximum.
.libPaths(c("C:/Users/adf44/source/r/wt-startchk-rev-lib", "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("RTMB", as.character(packageVersion("RTMB")), "frmtmb", as.character(packageVersion("frmtmb")),
    find.package("frmtmb"), "\n")
one <- function(lab, fo, d, st) {
  w <- character(); m <- character()
  run <- function(ctl) withCallingHandlers(frm(fo, data = d, start = st, control = ctl),
    warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") },
    message = function(x) { m <<- c(m, conditionMessage(x)); invokeRestart("muffleMessage") })
  fit <- run(frmtmb_control())
  ww <- w; w <- character()
  off <- run(frmtmb_control(starts = 0))
  ev <- fit$cert$evidence$starts
  # the fit from the default start alone (no user start), check off: the reference
  ref <- suppressWarnings(suppressMessages(frm(fo, data = d, control = frmtmb_control(starts = 0))))
  cat(sprintf("%s | reported ll %.4f code %d level %s pdHess %s | first(off) ll %.4f | default-start ll %.4f code %d level %s pdHess %s | moved %s gain %s reach %s refit %s\n",
              lab, as.numeric(logLik(fit)), fit$opt$convergence, fit$cert$level,
              format(fit$cache$sdr$pdHess %||% NA), as.numeric(logLik(off)), as.numeric(logLik(ref)),
              ref$opt$convergence, ref$cert$level, format(ref$cache$sdr$pdHess %||% NA),
              ev$moved, format(signif(ev$gain, 4)), ev$reach, ev$refit))
  cat("  sdr at return: reported", !is.null(fit$cache$sdr), "default", !is.null(ref$cache$sdr), "\n")
  cat("  reasons reported:", paste(names(fit$cert$reasons), collapse = ","), "\n")
  cat("  reasons of default-start fit:", paste(names(ref$cert$reasons), collapse = ","), "\n")
  if (length(ww)) cat("  warnings:", paste(substr(ww, 1, 160), collapse = " || "), "\n")
}
set.seed(31)
n <- 200
d <- data.frame(x = seq(0, 10, length.out = n), g = factor(rep(1:10, 20)))
d$x1 <- stats::rnorm(n); d$x2 <- d$x1
d$y0 <- sin(d$x) + stats::rnorm(n, 0, 0.3)
d$y <- d$y0
st <- list(beta = c("b_(Intercept)" = 3))
fo_re <- bf(y ~ sin(b * x) + a, b ~ 1, a ~ 1 + (1 | g), nl = TRUE)
one("sd_g 0 (boundary)", fo_re, d, st)
d$y <- d$y0 + stats::rnorm(10, 0, 0.5)[d$g]
one("sd_g 0.5 (interior)", fo_re, d, st)
d$y <- d$y0 + 0.3 * d$x1
fo_al <- bf(y ~ sin(b * x) + a, b ~ 1, a ~ 1 + x1 + x2, nl = TRUE)
one("alias x1 = x2", fo_al, d, list(beta = c("b_(Intercept)" = 3)))
cat("IRREG DONE\n")
