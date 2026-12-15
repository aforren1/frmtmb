# Reviewer (re-review, M1): the boundary case of startchk-rev-irreg.R with
# se = TRUE (sdreport at the fit, so pdHess is read by the irregular rule),
# and the verdicts of the kept refit against the default-start fit.
.libPaths(c("C:/Users/adf44/source/r/wt-startchk-rev-lib", "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("RTMB", as.character(packageVersion("RTMB")), "frmtmb", as.character(packageVersion("frmtmb")),
    find.package("frmtmb"), "\n")
set.seed(31)
n <- 200
d <- data.frame(x = seq(0, 10, length.out = n), g = factor(rep(1:10, 20)))
d$x1 <- stats::rnorm(n)
d$y <- sin(d$x) + stats::rnorm(n, 0, 0.3)
st <- list(beta = c("b_(Intercept)" = 3))
fo <- bf(y ~ sin(b * x) + a, b ~ 1, a ~ 1 + (1 | g), nl = TRUE)
cap <- function(expr) {
  w <- character()
  v <- withCallingHandlers(expr,
    warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") },
    message = function(x) invokeRestart("muffleMessage"))
  list(v = v, w = w)
}
for (se in c(FALSE, TRUE)) {
  a <- cap(frm(fo, data = d, start = st, se = se))
  b <- cap(frm(fo, data = d, se = se, control = frmtmb_control(starts = 0)))
  for (nm in c("start=3, check on", "default start, check off")) {
    r <- if (nm == "start=3, check on") a else b
    f <- r$v
    ev <- f$cert$evidence$starts
    cat(sprintf("se=%s %s | ll %.5f code %d level %s pdHess %s | sd_g %.3g | refit %s gain %s | reasons %s\n",
                se, nm, as.numeric(logLik(f)), f$opt$convergence, f$cert$level,
                format(f$cache$sdr$pdHess %||% NA), exp(f$estimates$theta[1]),
                ev$refit %||% "-", format(signif(ev$gain %||% NA, 4)),
                paste(names(f$cert$reasons), collapse = ",")))
    if (length(r$w)) cat("   warnings:", paste(substr(r$w, 1, 200), collapse = " || "), "\n")
    v <- cap(vcov(f))
    if (length(v$w)) cat("   vcov() warns:", paste(substr(v$w, 1, 200), collapse = " || "), "\n")
  }
}
cat("IRREG2 DONE\n")
# the irregular rule on the default-start fit (a boundary maximum that frm()
# rates "se"), under se = FALSE and se = TRUE
for (se in c(FALSE, TRUE)) {
  f <- suppressWarnings(suppressMessages(frm(fo, data = d, se = se,
                                             control = frmtmb_control(starts = 0))))
  cat(sprintf("irregular() on the default-start boundary fit, se=%s: '%s' (level %s)\n", se,
              paste(frmtmb:::cert_starts_irregular(f), collapse = "; "), f$cert$level))
}
# route B with that fit as the refit of the start = 3 fit: what is reported
first <- suppressWarnings(suppressMessages(frm(fo, data = d, start = st, se = TRUE,
                                               control = frmtmb_control(starts = 0))))
bnd <- suppressWarnings(suppressMessages(frm(fo, data = d, se = TRUE,
                                             control = frmtmb_control(starts = 0))))
r <- testthat::with_mocked_bindings(
  frmtmb:::cert_starts_route(first, list(), list(), 16L, frmtmb:::cert_hold_buffer(FALSE),
                             function(tpl) bnd),
  cert_start_check = function(fit, k) list(k = k, moved = TRUE, par = bnd$opt$par,
    gain = first$opt$objective - bnd$opt$objective, reach = 3L, agree = TRUE,
    comparable = TRUE, tape = "user", rejected = 0L, failed = 0L,
    value_fit = first$opt$objective, values = bnd$opt$objective,
    seconds = c(starts = 0, read = 0, refit = 0), runs = NULL),
  .package = "frmtmb")
cat(sprintf("route: reported ll %.4f (first %.4f, boundary refit %.4f) refit %s | records %s\n",
            -r$fit$opt$objective, -first$opt$objective, -bnd$opt$objective,
            r$fit$cache$cert_starts$refit,
            paste(vapply(r$records, `[[`, "", "reason"), collapse = ",")))
cat("IRREG2B DONE\n")
