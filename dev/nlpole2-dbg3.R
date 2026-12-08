# Lane nlpole2: on the ridge fits of the past design, what nl_limit_message()
# says, and the band's walls against the fit (seeds 9001 to 9005)
source("dev/nlpole2-common.R")
fm <- bf(y | trials(nt) ~ Vm * xp / (K + xp), Vm + K ~ 1, nl = TRUE)
for (s in 9001:9005) {
  set.seed(s)
  xp <- runif(200, 0.1, 5)
  d <- data.frame(xp = xp, nt = 10L)
  d$y <- rbinom(200, 10, plogis(-0.5 * xp / (-6 + xp)))
  f <- suppressWarnings(suppressMessages(frm(fm, family = binomial(),
                                             data = d)))
  t0 <- proc.time()[["elapsed"]]
  msg <- ns$nl_limit_message(f)
  el <- proc.time()[["elapsed"]] - t0
  lp <- Filter(function(q) !is.null(q$nl_body), f$frame$linpreds)[[1]]
  wl <- ns$nl_pole_walls(f$frame, lp, f$estimates, "beta", 2L,
                         ns$nl_denoms(lp$nl_body))[[1]]
  cat(sprintf("seed %d K %.4g lo %.4g hi %.4g dist/span %.3g limit %s (%.3f s)\n",
              s, f$estimates$beta[2], wl$lo, wl$hi, wl$dist / (wl$hi - wl$lo),
              if (is.null(msg)) "NULL" else substr(msg, 1, 160), el))
}
