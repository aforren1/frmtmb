# Lane nlpole, fix round 2 (short check finding 3): large dense fits,
# where |f0| is far above 5e3 and the gap beside the pole is about 2e-4
# wide. a / (x + b) on y = amp / (x - 2) + N(0, 1), x ~ U(0, 4), n 20000,
# amp 1 and 0.05, seeds 1 to 2. Each ROW: the default fit against the
# exact profile maximum (glob1()), its conditions, and every answer of
# nl_wall_rises() with the end's distance to its walls and whether the
# objective rose on each side (level both = no rise on either side).
#   Rscript dev/nlpole-large.R
source("dev/nlpole-common.R")
calls <- list()
suppressMessages(trace("nl_wall_rises", exit = quote({
  .f0 <- as.numeric(obj$fn(par))
  .ut <- 1e-10 * max(1, abs(.f0))
  .up <- vapply(walls[is.finite(walls)], function(w) {
    any(vapply(nl_wall_steps, function(t) {
      q <- par
      q[j] <- par[j] + t * (w - par[j])
      v <- as.numeric(obj$fn(q))
      !is.na(v) && v > .f0 + .ut
    }, NA))
  }, NA)
  .c <- get("calls", envir = globalenv())
  .c[[length(.c) + 1L]] <- list(ans = returnValue(), f0 = .f0, up = .up,
                                dist = abs(walls - par[j]))
  assign("calls", .c, envir = globalenv())
}), print = FALSE, where = ns))
for (amp in c(1, 0.05)) for (s in 1:2) {
  set.seed(s)
  x <- runif(20000, 0, 4)
  d <- data.frame(x = x, y = amp / (x - 2) + rnorm(20000, 0, 1))
  calls <- list()
  t0 <- proc.time()[["elapsed"]]
  r <- tt(frm(band_form, data = d))
  el <- proc.time()[["elapsed"]] - t0
  g <- glob1(d$x, d$y)
  se <- tryCatch(sqrt(diag(suppressWarnings(vcov(r)))), error = function(e) NA)
  cat(sprintf(paste0("ROW amp %.2f seed %d | ll %.6f b %.6f code %d se %s ",
                     "| w %s m %s | GLOB %.6f at %.6f short %.4f | t %.1f\n"),
              amp, s, llv(r), r$estimates$beta[2], r$opt$convergence,
              paste(signif(se, 3), collapse = " "), wsum(r), msum(r), g[1],
              g[2], g[1] - llv(r), el))
  for (cl in calls) {
    cat(sprintf("   RISES %s | f0 %.1f | up %s | dist %s\n", cl$ans, cl$f0,
                paste(cl$up, collapse = ","),
                paste(signif(cl$dist, 3), collapse = ",")))
  }
}
cat("DONE\n")
