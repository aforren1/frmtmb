# Lane nlpole: the release review's loose design (n 50, 0.2 / (x - 1.3) +
# N(0, 1.5)), seeds 1 to 12. What a start in EVERY gap between the rows'
# poles would reach and cost: for each gap, the optimizer from its middle
# with a at 0 (the default start) and at the default fit (frm(start =,
# nl_starts = FALSE)); the best of them against the exact profile maximum,
# and the evaluations of all the gap runs against those of the default fit.
# Also the residuals of the two rows beside the maximum's pole.
#   Rscript dev/nlpole-loose.R
source("dev/nlpole-common.R")
n_ev <- 0
suppressMessages(trace("optimize_obj", exit = quote({
  n_ev <<- n_ev + sum(returnValue()$evals %||% 0)
}), print = FALSE, where = ns))
pole <- 1.3
for (s in 1:12) {
  set.seed(930 + s)
  x <- runif(400, 0, 3)
  x <- x[abs(x - pole) > 0.5][1:50]
  d <- data.frame(x = x, y = 0.2 / (x - pole) + rnorm(50, 0, 1.5))
  g <- glob1(d$x, d$y)
  n_ev <- 0
  t0 <- proc.time()[["elapsed"]]
  r <- tt(frm(band_form, data = d))
  t_def <- proc.time()[["elapsed"]] - t0
  ev_def <- n_ev
  w <- sort(unique(-d$x))
  mids <- (w[-1] + w[-length(w)]) / 2
  n_ev <- 0
  t0 <- proc.time()[["elapsed"]]
  best <- -Inf
  a_fit <- if (iserr(r)) 0 else r$estimates$beta[1]
  for (m in mids) for (a0 in unique(c(0, a_fit))) {
    q <- tt(frm(band_form, data = d, start = list(beta = c(a0, m)),
                control = frmtmb_control(nl_starts = FALSE)))
    v <- llv(q)
    if (is.finite(v) && v > best) best <- v
  }
  t_all <- proc.time()[["elapsed"]] - t0
  # the rows beside the global pole, and their standardized residuals
  # under the maximum
  xb <- -g[2]
  i1 <- which.max(ifelse(d$x < xb, d$x, -Inf))
  i2 <- which.min(ifelse(d$x > xb, d$x, Inf))
  z <- 1 / (d$x - xb)
  a <- sum(d$y * z) / sum(z * z)
  sres <- sqrt(sum((d$y - a * z)^2) / 50)
  cat(sprintf(paste0("LOOSE %d | default %.6f short %.3f ev %d t %.2f | every ",
                     "gap (%d) best %.6f short %.3f ev %d t %.2f | rows beside ",
                     "pole %.3f %.3f y %.2f %.2f fitted %.2f %.2f sd %.2f\n"),
              s, llv(r), g[1] - llv(r), ev_def, t_def, length(mids), best,
              g[1] - best, n_ev, t_all, d$x[i1], d$x[i2], d$y[i1], d$y[i2],
              a * z[i1], a * z[i2], sres))
}
cat("DONE\n")
