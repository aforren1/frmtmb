# Lane quadanchor, item 5128: trace quad_fit() on asym_laplace() with
# (1 | g) (dev/quadanchor-ald.R's design): every optimizer run with its
# start and end or its error, every rule taped (MakeADFun with
# integrate =) with its value at the anchor, and the objective and
# gradient along the failing run (the optimizer's evaluations).
#   Rscript dev/quadanchor-aldtrace.R <lib|base> <seed>
a <- commandArgs(TRUE)
lib <- "C:/Users/adf44/source/r/wt-quadanchor-lib"
.libPaths(c(if (a[1] == "lib") lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
seed <- as.integer(a[2])
set.seed(seed)
d <- data.frame(x = rnorm(80), g = factor(rep(1:20, each = 4)))
d$y <- 1 + 0.5 * d$x + rnorm(20, 0, 0.7)[as.integer(d$g)] + rnorm(80)
fmt <- function(p) paste(format(p, digits = 4), collapse = " ")
patch <- function(name, f) {
  unlockBinding(name, ns)
  assign(name, f, envir = ns)
}
o_opt <- get("optimize_obj", ns)
patch("optimize_obj", function(obj, control,
                               bounds = list(lower = -Inf, upper = Inf),
                               par_units = NULL, verbose = 0L,
                               start_par = obj$par, tally = NULL) {
  quad <- is.null(obj$env$random) || !length(obj$env$random)
  n <- 0L
  last <- NULL
  w <- obj
  if (quad) {
    w$fn <- function(x, ...) {
      v <- obj$fn(x, ...)
      n <<- n + 1L
      last <<- list(x = x, v = v)
      v
    }
    w$gr <- function(x, ...) {
      g <- obj$gr(x, ...)
      if (!all(is.finite(g))) {
        cat(sprintf("    nonfinite gradient at %s (value %s): %s\n", fmt(x),
                    format(obj$fn(x)), fmt(g)))
      }
      g
    }
  }
  r <- tryCatch(o_opt(w, control, bounds, par_units, verbose,
                      start_par = start_par, tally = tally),
                error = function(e) {
                  cat(sprintf("  OPT[%s] from %s RAISED %s after %d fn; last %s value %s\n",
                              if (quad) "rule" else "lap", fmt(start_par),
                              conditionMessage(e), n,
                              if (is.null(last)) "-" else fmt(last$x),
                              if (is.null(last)) "-" else format(last$v)))
                  stop(e)
                })
  cat(sprintf("  OPT[%s] from %s to %s obj %.6f code %d %s\n",
              if (quad) "rule" else "lap", fmt(start_par), fmt(r$par),
              r$objective, r$convergence, r$message))
  r
})
w <- character()
r <- withCallingHandlers(
  tryCatch(frm(y ~ x + (1 | g), family = asym_laplace(), data = d,
               quadrature = TRUE), error = function(e) e),
  warning = function(x) {
    w <<- c(w, class(x)[1])
    invokeRestart("muffleWarning")
  }, message = function(x) invokeRestart("muffleMessage"))
cat("RESULT", if (inherits(r, "error")) substr(conditionMessage(r), 1, 200)
    else sprintf("fit ll %.4f", as.numeric(logLik(r))), "\n")
cat("warnings:", paste(w, collapse = ","), "\n")
