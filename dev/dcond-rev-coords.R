# Reviewer (d089 dcond): rerun the `basis` and `routeb` cases of
# dev/dcond-coords-probe.R on NEW ulp draws (k = 20..39) and count, by a
# trace, what the lane's LOW item and section 2 items 1-2 say happens:
#   - grad_headroom() calls (item 1: "each fit pays for the headroom
#     Hessian"),
#   - restart_result() calls inside optimize_obj() (item 2: "the restart
#     loop restarts every such fit once"), and the restart loop's own
#     gradient at the point the loop saw (not at the reported point).
# Run: Rscript dev/dcond-rev-coords.R > dev/dcond-rev-coords.log
.libPaths(c("C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
options(width = 220)
ns <- asNamespace("frmtmb")
f_ <- function(n) get(n, envir = ns)
.rev <- new.env()
reset <- function() {
  .rev$headroom <- 0L; .rev$restart <- 0L; .rev$oo <- 0L
  .rev$route_b <- 0L
}
reset()
suppressMessages({
  trace("grad_headroom", tracer = quote(.rev$headroom <- .rev$headroom + 1L),
        where = ns, print = FALSE)
  trace("restart_result", tracer = quote(.rev$restart <- .rev$restart + 1L),
        where = ns, print = FALSE)
  trace("optimize_obj", tracer = quote(.rev$oo <- .rev$oo + 1L),
        where = ns, print = FALSE)
})
make_data <- function(case, k) {
  set.seed(101)
  n <- 400
  g <- factor(rep(1:40, each = 10))
  z <- rnorm(n)
  b <- rnorm(40, 0, 0.5)[g]
  d <- data.frame(g = g, z = z)
  if (case == "basis") {
    d$y <- rpois(n, exp(0.5 + 0.3 * z + b))
    d$x <- (1e6 + z) * (1 + 2e-15 * k)
  } else {
    s <- rnorm(40, 0, 0.3)[g]
    d$y <- 1 + (0.5 + s) * z + b + rnorm(n)
    d$x <- (2000 + 3 * z) * (1 + 2e-15 * k)
  }
  d
}
res <- list()
for (case in c("basis", "routeb")) {
  for (k in 20:39) {
    d <- make_data(case, k)
    reset()
    w <- character(0)
    fit <- withCallingHandlers(
      switch(case,
             basis = frm(y ~ x + (1 | g), family = poisson(), data = d),
             routeb = frm(y ~ x + (1 + x | g), family = gaussian(), data = d)),
      warning = function(cnd) { w <<- c(w, class(cnd)[1L]); invokeRestart("muffleWarning") },
      message = function(cnd) invokeRestart("muffleMessage"))
    p <- fit$opt$par
    u <- rep_len(fit$par_units %||% 1, length(p))
    g_check <- f_("fit_outer_gr")(fit, p)
    cs <- f_("opt_coords")(fit$obj, "nlminb",
                          fit$cache$bounds %||% list(lower = -Inf, upper = Inf),
                          fit$par_units)
    g_loop <- cs$grad(as.numeric(fit$obj$gr(p))) * rep_len(cs$units %||% 1, length(p))
    gv <- fit$cache$grad_verdict
    res[[length(res) + 1L]] <- data.frame(
      case = case, k = k, check = max(abs(g_check * u)), loop_at_reported = max(abs(g_loop)),
      routeb = !is.null(fit$opt$prefit_point), conv = fit$opt$convergence,
      n_optimize_obj = .rev$oo, n_restart_result = .rev$restart,
      n_grad_headroom = .rev$headroom,
      headroom = if (is.null(gv)) NA else gv$headroom,
      warn = paste(unique(w), collapse = ","))
  }
}
all <- do.call(rbind, res)
utils::write.table(all, "dev/dcond-rev-coords.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
cat("BEGIN rev coords\n")
print(all, row.names = FALSE, digits = 3)
for (case in c("basis", "routeb")) {
  x <- all[all$case == case, ]
  cat(sprintf(paste("%-7s draws %d | check>1e-3 %d (min %.2e max %.2e) | loop@reported>1e-3 %d",
                    "| fits with >=1 restart_result call %d | fits with >=1 grad_headroom call %d",
                    "| warned %d | routeb %d\n"),
              case, nrow(x), sum(x$check > 1e-3), min(x$check), max(x$check),
              sum(x$loop_at_reported > 1e-3), sum(x$n_restart_result > 0),
              sum(x$n_grad_headroom > 0), sum(nzchar(x$warn)), sum(x$routeb)))
}
cat("END rev coords\n")
