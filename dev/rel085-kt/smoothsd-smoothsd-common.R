# rel085 key-table copy (lane smoothsd) of dev/smoothsd-common.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - SMOOTHSD_ARM=after libs: c(rellib-r24, user lib) (was wt-smoothsd-lib, rellib-r23, user lib); before: c(rellib-r23, user lib) (unchanged)
#   - FRMTMB_STAN_CACHE: frmtmb-wt-smoothsd/dev/stan-cache -> frmtmb-wt-rel085/dev/stan-cache
# ----- original script follows -----
# Common setup of lane smoothsd's scripts (round of 2026-11-22).
# SMOOTHSD_ARM = before reads rellib-r23 (frmtmb 0.84.0 at 4d90f037);
# after (the default) puts the lane's library first.
arm <- Sys.getenv("SMOOTHSD_ARM", "after")
libs <- c(if (arm == "after") "C:/Users/adf44/source/r/rellib-r24" else
            "C:/Users/adf44/source/r/rellib-r23",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
.libPaths(libs)
Sys.setenv(R_MAKEVARS_USER = "C:/Users/adf44/Documents/.R/Makevars.win",
           FRMTMB_STAN_CACHE =
             "C:/Users/adf44/source/r/frmtmb-wt-rel085/dev/stan-cache")
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")),
    as.character(packageVersion("frmtmb")), "arm:", arm, "\n")
# run expr, keep its value, warnings (class and text) and messages
tt <- function(expr) {
  w <- character(0); wc <- character(0); m <- character(0)
  v <- tryCatch(withCallingHandlers(expr,
    warning = function(c) {
      w <<- c(w, conditionMessage(c)); wc <<- c(wc, class(c)[1])
      invokeRestart("muffleWarning")
    },
    message = function(c) {
      m <<- c(m, conditionMessage(c))
      invokeRestart("muffleMessage")
    }),
    error = function(e) structure(list(msg = conditionMessage(e)),
                                  class = "tterr"))
  if (is.null(v)) v <- list()
  attr(v, "w") <- w; attr(v, "wc") <- wc; attr(v, "m") <- m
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
# the F11 data of dev/nlstop2-f11.R
f11_data <- function(seed) {
  set.seed(seed)
  d <- suppressMessages(mgcv::gamSim(eg = 6, n = 200, verbose = FALSE))
  d$z <- runif(nrow(d))
  d$g <- factor(sample(c("a", "b", "c"), nrow(d), TRUE))
  d$g8 <- factor(sample(letters[1:8], nrow(d), TRUE))
  d$gr <- factor(rep(1:20, length.out = nrow(d)))
  d$y <- d$y + 0.6 * rnorm(20)[d$gr]
  d
}
