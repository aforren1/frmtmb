# Reviewer of lane nlpole2: common setup. RV_ARM = before drops the lane lib.
arm <- Sys.getenv("RV_ARM", "after")
libs <- c(if (arm == "after") "C:/Users/adf44/source/r/wt-nlpole2-lib",
          "C:/Users/adf44/source/r/rellib-r27",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", dirname(find.package("frmtmb")),
    as.character(packageVersion("frmtmb")), "arm:", arm,
    "brms", tryCatch(as.character(packageVersion("brms")),
                     error = function(e) "none"),
    "has nl_mono_walls:", exists("nl_mono_walls", envir = ns), "\n")
`%||%` <- function(a, b) if (is.null(a)) b else a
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
# gradient max abs and Hessian eigenvalues of the objective at the fit
maxchk <- function(r) {
  if (iserr(r) || is.null(r$obj)) return("NA")
  p <- r$opt$par
  g <- tryCatch(as.numeric(r$obj$gr(p)), error = function(e) NA)
  H <- tryCatch(r$obj$he(p), error = function(e) NULL)
  ev <- if (is.matrix(H)) eigen((H + t(H)) / 2, symmetric = TRUE,
                                only.values = TRUE)$values else NA
  sprintf("grad %.2e eigmin %.3e eigmax %.3e", max(abs(g)), min(ev), max(ev))
}
