# Common setup of lane nlpole2's scripts (round of 2026-12-05).
# NLPOLE2_ARM = before reads rellib-r27 (frmtmb 0.87.1 at 259949fc); after
# (the default) puts the lane's library first.
arm <- Sys.getenv("NLPOLE2_ARM", "after")
libs <- c(if (arm == "after") "C:/Users/adf44/source/r/wt-nlpole2-lib",
          "C:/Users/adf44/source/r/rellib-r27",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
.libPaths(libs)
Sys.setenv(R_MAKEVARS_USER = "C:/Users/adf44/Documents/.R/Makevars.win",
           FRMTMB_STAN_CACHE =
             "C:/Users/adf44/source/r/frmtmb-wt-nlpole2/dev/stan-cache")
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", dirname(find.package("frmtmb")),
    as.character(packageVersion("frmtmb")), "arm:", arm,
    "brms", tryCatch(as.character(packageVersion("brms")),
                     error = function(e) "none"), "\n")
`%||%` <- function(a, b) if (is.null(a)) b else a
# run expr; keep its value, and the classes and texts of its conditions
tt <- function(expr) {
  w <- character(0); wc <- character(0); m <- character(0)
  mc <- character(0)
  v <- tryCatch(withCallingHandlers(expr,
    warning = function(c) {
      w <<- c(w, conditionMessage(c)); wc <<- c(wc, class(c)[1])
      invokeRestart("muffleWarning")
    },
    message = function(c) {
      m <<- c(m, conditionMessage(c)); mc <<- c(mc, class(c)[1])
      invokeRestart("muffleMessage")
    }),
    error = function(e) structure(list(msg = conditionMessage(e)),
                                  class = "tterr"))
  if (is.null(v)) v <- list()
  attr(v, "w") <- w; attr(v, "wc") <- wc
  attr(v, "m") <- m; attr(v, "mc") <- mc
  v
}
iserr <- function(x) inherits(x, "tterr")
llv <- function(r) {
  if (iserr(r) || is.null(r$opt)) return(NA_real_)
  v <- suppressWarnings(as.numeric(logLik(r)))
  if (is.finite(v)) v else NA_real_
}
wsum <- function(r) {
  wc <- attr(r, "wc")
  if (length(wc)) paste(unique(wc), collapse = "+") else "-"
}
msum <- function(r) {
  mc <- attr(r, "mc")
  if (length(mc)) paste(unique(mc), collapse = "+") else "-"
}
# exact profile log-likelihood of y ~ a * z + N(0, s), a and s out
prof_z <- function(z, y) {
  a <- sum(y * z) / sum(z * z)
  rss <- sum((y - a * z)^2)
  n <- length(y)
  -n / 2 * (log(2 * pi * rss / n) + 1)
}
# the maximum over w of prof_z(1 / (w - x), y): every gap between adjacent
# walls x_i maximized by optimize(), and each side beyond them out to
# `far` (w is the value of the denominator's g(c), walls at w = x_i)
glob_w <- function(x, y, lo_lim = -Inf, far = 1e3) {
  w <- sort(unique(x))
  r <- diff(range(w))
  iv <- rbind(cbind(w[-length(w)], w[-1L]),
              c(max(lo_lim, w[1] - far * r), w[1]),
              c(w[length(w)], w[length(w)] + far * r))
  best <- c(-Inf, NA)
  for (i in seq_len(nrow(iv))) {
    if (!(iv[i, 2] > iv[i, 1])) next
    o <- optimize(function(ww) prof_z(1 / (ww - x), y), iv[i, ],
                  maximum = TRUE, tol = 1e-12)
    if (is.finite(o$objective) && o$objective > best[1]) {
      best <- c(o$objective, o$maximum)
    }
  }
  best
}
