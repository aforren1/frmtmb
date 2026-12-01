# Lane quadanchor, fix round 2: what quad_fit()'s `hold` does on one fit:
# its input point, the held positions, the optimizer's end and score.
#   Rscript dev/quadanchor-holdtrace.R <case> <k>
a <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-quadanchor-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
src <- readLines("dev/quadanchor-probe.R")
eval(parse(text = src[grep("^sn <- ", src):(grep("^m <- make", src) - 1L)]))
exact_tol <- 1e-9
m <- make(a[1])
d <- m$d
d$y <- d$y * (1 + 2e-15 * as.integer(a[2]))
ax <- a[1] == "alphax"
o_opt <- get("optimize_obj", ns)
unlockBinding("optimize_obj", ns)
assign("optimize_obj", function(obj, control, bounds = list(lower = -Inf, upper = Inf), par_units = NULL, verbose = 0L, start_par = obj$par, tally = NULL) {
  fixed <- length(bounds$lower) > 1 && any(bounds$lower == bounds$upper)
  r <- tryCatch(o_opt(obj, control, bounds, par_units, verbose, start_par, tally), error = function(e) { if (fixed) cat("  HOLDOPT error:", conditionMessage(e), "
"); stop(e) })
  if (fixed) cat("  HOLDOPT end", format(r$par, digits = 4), "obj", r$objective, "code", r$convergence, r$message, "
")
  r
}, envir = ns)
o_qf <- get("quad_fit", ns)
unlockBinding("quad_fit", ns)
assign("quad_fit", function(...) {
  out <- o_qf(...)
  h <- out$hold
  out$hold <- function(par, hold, toward = par) {
    t0 <- proc.time()[["elapsed"]]
    r <- h(par, hold, toward)
    cat(sprintf("HOLD idx %s in %s score_in %s -> %s score %s exact_in %.5f exact_out %s (%.1f s)\n",
                paste(hold, collapse = ","),
                paste(format(par, digits = 4), collapse = " "),
                format(out$score(par)),
                if (is.null(r)) "NULL" else
                  paste(format(r$par, digits = 4), collapse = " "),
                if (is.null(r)) "-" else format(r$value),
                exact_ll(par, d, ax),
                if (is.null(r)) "-" else format(exact_ll(r$par, d, ax)),
                proc.time()[["elapsed"]] - t0))
    r
  }
  out
}, envir = ns)
f <- suppressWarnings(frm(m$fo, family = skew_normal(), data = d,
                          quadrature = TRUE, start = list(betad = m$start)))
cat("FIT exact", exact_ll(f$opt$par, d, ax), "alpha",
    format(f$opt$par[names(f$opt$par) == "betad"][-1]), "\n")
