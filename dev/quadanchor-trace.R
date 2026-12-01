# Lane quadanchor: trace one quadrature fit of dev/quadanchor-probe.R's
# cases. Logs every optimizer run started from a given point (the
# escapes' restarts and the settle rounds) with its end and the exact
# marginal log-likelihood there, every escape_stationary() call, and on
# the lane build every score() call.
#   Rscript dev/quadanchor-trace.R <lib|base> <case> <k>
a <- commandArgs(TRUE)
lib <- "C:/Users/adf44/source/r/wt-quadanchor-lib"
.libPaths(c(if (a[1] == "lib") lib, "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
case <- a[2]
k <- as.integer(a[3])
src <- readLines("dev/quadanchor-probe.R")
eval(parse(text = src[grep("^sn <- ", src):(grep("^m <- make", src) - 1L)]))
m <- make(case)
d <- m$d
d$y <- d$y * (1 + 2e-15 * k)
ax <- case == "alphax"
cat("lib:", dirname(find.package("frmtmb")), "\n")
alpha_of <- function(par) {
  b <- par[names(par) == "betad"]
  paste(format(b[-1], digits = 5), collapse = ",")
}
ex <- function(par) tryCatch(exact_ll(par, d, ax), error = function(e) NA)
patch <- function(name, f) {
  unlockBinding(name, ns)
  assign(name, f, envir = ns)
}
o_opt <- get("optimize_obj", ns)
patch("optimize_obj", function(obj, control,
                               bounds = list(lower = -Inf, upper = Inf),
                               par_units = NULL, verbose = 0L,
                               start_par = obj$par, tally = NULL) {
  r <- tryCatch(o_opt(obj, control, bounds, par_units, verbose,
                      start_par = start_par, tally = tally),
                error = function(e) {
                  cat(sprintf("  OPT from %s RAISED %s\n",
                              if (is.null(start_par)) "-" else
                                alpha_of(start_par),
                              conditionMessage(e)))
                  stop(e)
                })
  cat(sprintf("  OPT from %s to %s obj %.8f code %d exact %.6f\n",
              if (is.null(start_par)) "-" else alpha_of(start_par),
              alpha_of(r$par), r$objective, r$convergence, ex(r$par)))
  r
})
o_esc <- get("escape_stationary", ns)
patch("escape_stationary", function(obj, opt, frame, ...) {
  cat(sprintf("ESC in alpha %s obj %.8f\n", alpha_of(opt$par),
              opt$objective))
  r <- o_esc(obj, opt, frame, ...)
  cat(sprintf("ESC out alpha %s obj %.8f exact %.6f gain %s\n",
              alpha_of(r$par), r$objective, ex(r$par),
              paste(format(r$stationary_escape, digits = 4),
                    collapse = "/")))
  r
})
o_qf <- get("quad_fit", ns)
patch("quad_fit", function(...) {
  out <- o_qf(...)
  if (is.function(out$score)) {
    s <- out$score
    out$score <- function(par) {
      v <- s(par)
      cat(sprintf("  SCORE alpha %s value %.8f exact %.6f\n",
                  alpha_of(par), v, ex(par)))
      v
    }
  }
  out
})
w <- character()
f <- withCallingHandlers(
  frm(m$fo, family = skew_normal(), data = d, quadrature = TRUE,
      start = list(betad = m$start)),
  warning = function(x) {
    w <<- c(w, paste0(class(x)[1], ": ", substr(conditionMessage(x), 1,
                                                160)))
    invokeRestart("muffleWarning")
  },
  message = function(x) invokeRestart("muffleMessage"))
cat(sprintf("FIT %s k %d ll %.8f exact %.8f alpha %s code %d\n", case, k,
            as.numeric(logLik(f)), ex(f$opt$par), alpha_of(f$opt$par),
            f$opt$convergence))
for (x in w) cat("  WARN", x, "\n")
