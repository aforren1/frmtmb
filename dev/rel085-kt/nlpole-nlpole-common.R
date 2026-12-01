# rel085 key-table copy (lane nlpole) of dev/nlpole-common.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - NLPOLE_ARM=after libs: c(rellib-r24, user lib) (was wt-nlpole-lib, rellib-r23, user lib); before: c(rellib-r23, user lib) (unchanged)
#   - FRMTMB_STAN_CACHE: frmtmb-wt-nlpole/dev/stan-cache -> frmtmb-wt-rel085/dev/stan-cache
# ----- original script follows -----
# Common setup of lane nlpole's scripts (round of 2026-11-22).
# NLPOLE_ARM = before reads rellib-r23 (frmtmb 0.84.0 at 4d90f037); after
# (the default) puts the lane's library first.
arm <- Sys.getenv("NLPOLE_ARM", "after")
libs <- c(if (arm == "after") "C:/Users/adf44/source/r/rellib-r24" else
            "C:/Users/adf44/source/r/rellib-r23",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
.libPaths(libs)
Sys.setenv(R_MAKEVARS_USER = "C:/Users/adf44/Documents/.R/Makevars.win",
           FRMTMB_STAN_CACHE =
             "C:/Users/adf44/source/r/frmtmb-wt-rel085/dev/stan-cache")
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", dirname(find.package("frmtmb")),
    as.character(packageVersion("frmtmb")), "arm:", arm, "\n")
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
# the review's band data (dev/reviews/nlstop2-review-pole.R section 8):
# y = 1 / (x - 2) + N(0, 0.2), x ~ U(0, 4) without |x - 2| < hole
band_data <- function(seed, hole = 0.3, n = 400, pole = 2, sd = 0.2) {
  set.seed(seed)
  x <- runif(n, 0, 4)
  x <- x[abs(x - pole) > hole]
  d <- data.frame(x = x)
  d$y <- 1 / (d$x - pole) + rnorm(nrow(d), 0, sd)
  d
}
band_form <- bf(y ~ a / (x + b), a + b ~ 1, nl = TRUE)
# exact profile log-likelihood of y ~ a / (x + b) + N(0, s), a and s out
prof1 <- function(x, y, b) {
  vapply(b, function(bb) {
    z <- 1 / (x + bb)
    a <- sum(y * z) / sum(z * z)
    rss <- sum((y - a * z)^2)
    n <- length(y)
    -n / 2 * (log(2 * pi * rss / n) + 1)
  }, 1)
}
# the global maximum of prof1 over b: every gap between adjacent walls
# -x_i maximized by optimize(), and each side beyond the walls
glob1 <- function(x, y) {
  w <- sort(unique(-x))
  r <- diff(range(w))
  best <- c(-Inf, NA)
  iv <- rbind(cbind(w[-length(w)], w[-1L]),
              c(w[1] - 1e3 * r, w[1]), c(w[length(w)], w[length(w)] + 1e3 * r))
  for (i in seq_len(nrow(iv))) {
    o <- optimize(function(bb) prof1(x, y, bb), iv[i, ], maximum = TRUE,
                  tol = 1e-12)
    if (is.finite(o$objective) && o$objective > best[1]) {
      best <- c(o$objective, o$maximum)
    }
  }
  best
}
