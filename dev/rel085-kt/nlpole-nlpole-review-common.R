# rel085 key-table copy (lane nlpole) of dev/reviews/nlpole-review-common.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - REV_ARM=after .libPaths: c(rellib-r24, user lib) (was wt-nlpole-lib, rellib-r23, user lib); before: c(rellib-r23, user lib) (unchanged)
#   - FRMTMB_STAN_CACHE: frmtmb-wt-nlpole/dev/stan-cache -> frmtmb-wt-rel085/dev/stan-cache
#   - added one cat("lib: frmtmb <version> from <library>") line (output only)
# ----- original script follows -----
# Review of lane nlpole (2026-11-24): shared setup.
# REV_ARM = before reads rellib-r23 only; after (default) puts the lane's
# library first.
arm <- Sys.getenv("REV_ARM", "after")
.libPaths(c(if (arm == "after") "C:/Users/adf44/source/r/rellib-r24" else
              "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
Sys.setenv(FRMTMB_STAN_CACHE =
             "C:/Users/adf44/source/r/frmtmb-wt-rel085/dev/stan-cache")
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", dirname(find.package("frmtmb")), "arm:", arm, "\n")
cat("lib: frmtmb", format(packageVersion("frmtmb")), "from", dirname(find.package("frmtmb")), "\n")
`%||%` <- function(a, b) if (is.null(a)) b else a
# value plus condition classes and texts
tt <- function(expr) {
  w <- character(0); m <- character(0); wt <- character(0)
  mt <- character(0)
  v <- tryCatch(withCallingHandlers(expr,
    warning = function(c) {
      w <<- c(w, class(c)[1]); wt <<- c(wt, conditionMessage(c))
      invokeRestart("muffleWarning")
    },
    message = function(c) {
      m <<- c(m, class(c)[1]); mt <<- c(mt, conditionMessage(c))
      invokeRestart("muffleMessage")
    }),
    error = function(e) structure(list(msg = conditionMessage(e)),
                                  class = "reverr"))
  if (is.null(v)) v <- list()
  attr(v, "w") <- w; attr(v, "m") <- m
  attr(v, "wt") <- wt; attr(v, "mt") <- mt
  v
}
iserr <- function(r) inherits(r, "reverr")
ll <- function(r) {
  if (iserr(r)) return(NA_real_)
  suppressWarnings(as.numeric(logLik(r)))
}
cls <- function(r, k) {
  x <- unique(attr(r, k))
  if (length(x)) paste(x, collapse = "+") else "-"
}
desc <- function(tag, r) {
  if (iserr(r)) return(cat(tag, "| ERROR", r$msg, "\n"))
  b <- r$estimates$beta
  se <- tryCatch(suppressWarnings(sqrt(diag(vcov(r)))),
                 error = function(e) NA)
  cat(sprintf("%s | ll %.6f code %s | beta %s | se %s | warn %s | msg %s\n",
              tag, ll(r), r$opt$convergence,
              paste(signif(b, 7), collapse = " "),
              paste(signif(se, 3), collapse = " "),
              cls(r, "w"), cls(r, "m")))
}
