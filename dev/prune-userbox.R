# nonfinite_not_converged() on and off where a caller's own optimizer gets
# the closed box (the corpus case c-po-nonfin-userbox and its start on the
# bound). Rscript dev/prune-userbox.R <lib>
.libPaths(c(commandArgs(TRUE)[1], "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb)); source("dev/prune-lib.R"); ns <- asNamespace("frmtmb")
o <- get("nonfinite_not_converged", ns)
bx <- function(par, fn, gr, lower, upper, control) stats::nlminb(par, fn, gr, lower = lower, upper = upper, control = control)
for (s in 1:4) for (pr in c("beta(2, 2)", "lognormal(0, 1)", "gamma(2, 1)")) for (st in c("cold", "bound")) for (z in c("on", "off")) {
  f <- o; if (z == "off") body(f) <- pr_off$nonfinite_not_converged
  unlockBinding("nonfinite_not_converged", ns); assign("nonfinite_not_converged", f, ns)
  set.seed(s); n <- 120; d <- data.frame(z = rnorm(n)); d$y <- 1 - 0.5 * d$z + rnorm(n, sd = 0.3); w <- character(0)
  P <- if (pr == "beta(2, 2)") set_prior(pr, class = "b", coef = "z", lb = 0, ub = 1) else set_prior(pr, class = "b", coef = "z", lb = 0)
  a <- list(y ~ z, data = d, prior = P, control = frmtmb_control(optimizer = bx))
  if (st == "bound") a$start <- list(beta = c(1, 0))
  m <- withCallingHandlers(tryCatch(do.call(frm, a), error = function(e) e),
    warning = function(c) { w <<- c(w, class(c)[1]); invokeRestart("muffleWarning") }, message = function(c) invokeRestart("muffleMessage"))
  cat(s, pr, st, z, if (inherits(m, "error")) paste("ERR", substr(conditionMessage(m), 1, 80)) else
    paste("obj", format(m$opt$objective), "code", m$opt$convergence, paste(unique(w), collapse = ";")), "\n")
}
