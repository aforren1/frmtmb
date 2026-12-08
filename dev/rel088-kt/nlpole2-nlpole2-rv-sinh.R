# Reviewer of lane nlpole2: monotone denominators with the pole outside
# the data, where the default fit runs beyond the band on the side where
# g(b) runs to -Inf (a ridge to a linear limit). y = 1 / (6 - x) + noise,
# x in U(0.1, 5). Default fit against the fit from the pole, and what the
# escape reads at the default fit.
source("C:/Users/adf44/source/r/frmtmb-wt-rel088/dev/rel088-kt/nlpole2-nlpole2-rv-common.R")
ctl <- frmtmb_control(nl_starts = FALSE)
bodies <- list(
  sinh = list(f = bf(y ~ a / (sinh(b) - x), a + b ~ 1, nl = TRUE), b = asinh(6)),
  cube = list(f = bf(y ~ a / (b^3 - x), a + b ~ 1, nl = TRUE), b = 6^(1/3)),
  pow5 = list(f = bf(y ~ a / (b^5 - x), a + b ~ 1, nl = TRUE), b = 6^(1/5)),
  exp = list(f = bf(y ~ a / (exp(b) - x), a + b ~ 1, nl = TRUE), b = log(6)),
  lin = list(f = bf(y ~ a / (b - x), a + b ~ 1, nl = TRUE), b = 6))
for (nm in names(bodies)) for (s in 1:5) {
  set.seed(s)
  n <- 200
  d <- data.frame(x = runif(n, 0.1, 5))
  d$y <- 1 / (6 - d$x) + rnorm(n, 0, 0.05)
  bd <- bodies[[nm]]
  q <- tt(frm(bd$f, data = d))
  ref <- tt(frm(bd$f, data = d, control = ctl, start = list(beta = c(1, bd$b))))
  lm <- if (!iserr(q)) tryCatch(!is.null(ns$nl_limit_message(q)), error = function(e) NA) else NA
  pr <- NA
  if (!iserr(q) && exists("nl_pole_walls", envir = ns)) {
    lp <- Filter(function(z) !is.null(z$nl_body), q$frame$linpreds)[[1L]]
    wl <- tryCatch(ns$nl_pole_walls(q$frame, lp, q$estimates, "beta", 2L,
                                    ns$nl_denoms(lp$nl_body)), error = function(e) NULL)
    pr <- if (is.null(wl)) "nowalls" else paste(vapply(wl, function(w) sprintf("[%.3g,%.3g] pressed %s", w$lo, w$hi, ns$nl_pole_pressed(w)), ""), collapse = ";")
  }
  cat(sprintf("SINH %s s%d | default ll %.6f code %s a %.5g b %.5g warn %s msg %s | ref ll %.6f b %.5g | short %.3f | limitmsg %s | walls %s | %s\n",
              nm, s, llv(q), if (iserr(q)) "ERR" else q$opt$convergence,
              if (iserr(q)) NA else q$estimates$beta[1], if (iserr(q)) NA else q$estimates$beta[2],
              wsum(q), msum(q), llv(ref), if (iserr(ref)) NA else ref$estimates$beta[2],
              llv(ref) - llv(q), lm, pr, maxchk(q)))
  flush.console()
}
cat("DONE\n")
