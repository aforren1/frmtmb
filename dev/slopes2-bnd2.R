# Lane slopes2, item 5778: the pre-fit of the proportional-slope design
# (dev/slopes2-bnd.R): its code, message, the eigenvalues of its outer
# Hessian in its own units, and its correlation; then the reported fit
# with route (b)'s soundness gate opened in the session (arm "open"),
# to see what reporting the pre-fit's point would say.
# Usage: Rscript dev/slopes2-bnd2.R <lib|base> <seeds> <plain|open>
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] == "lib") "C:/Users/adf44/source/r/wt-slopes2-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("arm", a[1], a[3], "lib:", dirname(find.package("frmtmb")), "\n")
if (a[3] == "open") {
  assignInNamespace("autoscale_fit_sound", function(fit) TRUE, "frmtmb")
}
for (seed in eval(parse(text = a[2]))) {
  set.seed(seed)
  g <- factor(rep(1:20, each = 15))
  z <- stats::rnorm(300)
  b0 <- stats::rnorm(20, 0, 0.6)
  d <- data.frame(g = g, x = 2000 + 3 * z,
                  y = 0.5 + b0[g] + 0.5 * b0[g] * z + 0.3 * z +
                    stats::rnorm(300))
  dz <- d
  dz$x <- (d$x - mean(d$x)) / sd(d$x)
  out <- character(0)
  fd <- withCallingHandlers(frm(y ~ 1 + (1 + x | g), data = d),
    warning = function(x) {
      out <<- c(out, paste("W", class(x)[1]))
      invokeRestart("muffleWarning")
    }, message = function(m) {
      out <<- c(out, paste("M", class(m)[1]))
      invokeRestart("muffleMessage")
    })
  fz <- suppressMessages(frm(y ~ 1 + (1 + x | g), data = dz))
  # the pre-fit, as the default runs it
  fr <- frm(y ~ 1 + (1 + x | g), data = d, dry_run = "frame")
  plan <- ns$autoscale_decide(fr, frmtmb_control(), FALSE)
  pf <- tryCatch({
    pre <- ns$autoscale_prefit(fd$spec, fd$frame, fd$bform, fd$call,
                               REML = FALSE, start = NULL,
                               control = fd$control, lower = NULL,
                               upper = NULL, prior = NULL,
                               quadrature = FALSE, plan = plan)
    s <- pre$fit
    u <- s$par_units %||% rep(1, length(s$opt$par))
    H <- stats::optimHess(s$opt$par / u, function(q) s$obj$fn(q * u),
                          function(q) s$obj$gr(q * u) * u)
    ev <- eigen((H + t(H)) / 2, symmetric = TRUE, only.values = TRUE)$values
    sprintf("pre-fit code %d (%s) conv %s ev %s theta %s",
            s$opt$convergence, s$opt$message, pre$converged,
            paste(signif(ev, 3), collapse = " "),
            paste(signif(s$opt$par[names(s$opt$par) == "theta"], 4),
                  collapse = " "))
  }, error = function(e) paste("pre-fit error", conditionMessage(e)))
  cat(sprintf("seed %d ll D - Z %.3e conv %d rb %s | %s\n  conditions: %s\n",
              seed, as.numeric(logLik(fd)) - as.numeric(logLik(fz)),
              fd$opt$convergence, !is.null(fd$opt$prefit_point), pf,
              paste(out, collapse = ", ")))
}
cat("END\n")
