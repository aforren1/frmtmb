# Reviewer: test-fit-restart "a ridge that bends", 20 roundings of y, the
# check on (default): what each reported fit says. Does any end quiet on
# the ridge (no nl_limit, no warning) after a move?
.libPaths(c("C:/Users/adf44/source/r/wt-startchk-rev-lib", "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("RTMB", as.character(packageVersion("RTMB")), "frmtmb", as.character(packageVersion("frmtmb")),
    find.package("frmtmb"), "\n")
ns <- asNamespace("frmtmb")
for (k in 0:19) {
  set.seed(2)
  d <- data.frame(x = runif(1000, 0, 3))
  d$y <- 2 * d$x + rnorm(1000, 0, 0.5)
  d$y <- d$y * (1 + 2e-15 * k)
  w <- character(); m <- character()
  fit <- withCallingHandlers(
    frm(bf(y ~ a * (exp(b * x) - 1), a + b ~ 1, nl = TRUE), data = d,
        start = list(beta = c(2, 0.5))),
    warning = function(x) { w <<- c(w, class(x)[1]); invokeRestart("muffleWarning") },
    message = function(x) { m <<- c(m, class(x)[1]); invokeRestart("muffleMessage") })
  ev <- fit$cert$evidence$starts
  lim <- !is.null(ns$nl_limit_message(fit))
  cat(sprintf("k %2d | ll %.6f code %d | level %s | reasons %s | starts %s | moved %s gain %s reach %s refit %s | nomax %s | nl_limit %s | warnings %d\n",
              k, as.numeric(logLik(fit)), fit$opt$convergence, fit$cert$level,
              paste(names(fit$cert$reasons), collapse = ","),
              if (is.null(ev)) "none" else "ran", ev$moved, format(signif(ev$gain %||% NA, 4)),
              ev$reach, ev$refit, paste(fit$cache$cert_starts_nomax, collapse = ","), lim, length(w)))
}
cat("RIDGE DONE\n")
