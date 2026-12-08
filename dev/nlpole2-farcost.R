# Lane nlpole2: the maximum test of a "far" run (nl_far_at_max()): its
# answer and its cost per call, on the designs that run it.
#   past    binomial Vm * xp / (K + xp), seeds 9001 to 9020 (kept)
#   mm55    bernoulli mm_data(55) of test-fit-restart.R, xp (1 + 2e-15 k),
#           k 0 to 4 (the ridge; refused)
#   mmlin   gaussian Vm * x / (K + x), 50 rows, seed 5, default and with
#           start (1, 1) (kept, 12.426217)
# Per call: the time as called (the fit's cache as the refit left it),
# and the cold time, the mean of 10 calls with the analysis's cache
# entry removed first (proc.time ticks at 10 ms, so each is a sum).
source("dev/nlpole2-common.R")
calls <- new.env()
calls$rows <- list()
# the untraced check, for the cold calls inside the trace
far0 <- ns$nl_far_at_max
suppressMessages(trace("nl_far_at_max", where = ns, print = FALSE,
  tracer = quote(.fc_t0 <- proc.time()[["elapsed"]]),
  exit = quote({
    .fc_el <- proc.time()[["elapsed"]] - .fc_t0
    .fc_ans <- returnValue()
    .fc_t1 <- proc.time()[["elapsed"]]
    for (.fc_i in 1:10) {
      if (is.environment(r$fit$cache)) {
        suppressWarnings(rm(list = intersect(c("se_fit_an"),
                                             ls(r$fit$cache)),
                            envir = r$fit$cache))
      }
      get("far0", envir = globalenv())(r)
    }
    .fc_cold <- (proc.time()[["elapsed"]] - .fc_t1) / 10
    .fc_an <- ns$se_fit_analysis(r$fit, force = TRUE)
    cat(sprintf(paste0("FAR K %.6g code %d ll %.6f | at max %s | lost %s |",
                       " as called %.3f s cold %.4f s\n"),
                r$fit$estimates$beta[2], r$fit$opt$convergence,
                as.numeric(logLik(r$fit)), .fc_ans,
                if (length(.fc_an$lost)) paste(unique(.fc_an$lost),
                                               collapse = "+") else "-",
                .fc_el, .fc_cold))
    .fc <- get("calls", envir = globalenv())
    .fc$rows[[length(.fc$rows) + 1L]] <- c(.fc_el, .fc_cold)
  })))
row <- function(tag, r) {
  cat(sprintf("ROW %s | ll %.6f code %s K %.6g warn %s msg %s | limit %s\n",
              tag, llv(r), r$opt$convergence, r$estimates$beta[2],
              wsum(r), msum(r), !is.null(ns$nl_limit_message(r))))
}
fm <- bf(y | trials(nt) ~ Vm * xp / (K + xp), Vm + K ~ 1, nl = TRUE)
for (s in 9001:9020) {
  set.seed(s)
  xp <- runif(200, 0.1, 5)
  d <- data.frame(xp = xp, nt = 10L)
  d$y <- rbinom(200, 10, plogis(-0.5 * xp / (-6 + xp)))
  row(paste("past", s), tt(frm(fm, family = binomial(), data = d)))
}
set.seed(55 * 1000 + 1)
n <- 300
d <- data.frame(x = round(rnorm(n), 3), z = round(rnorm(n), 3),
                w = round(rnorm(n), 3), xp = round(runif(n, 0.1, 5), 3),
                xq = round(runif(n, 0, 5), 3),
                xb = round(runif(n, 0, 3000), 1),
                g = factor(sample(1:15, n, TRUE)))
d$ug <- rnorm(15, 0, 0.4)[d$g]
d$y <- rbinom(n, 1, plogis(3 * d$xp / (1 + d$xp) - 2))
fb <- bf(y ~ Vm * xp / (K + xp), Vm + K ~ 1, nl = TRUE)
for (k in 0:4) {
  dk <- d
  dk$xp <- dk$xp * (1 + 2e-15 * k)
  row(paste("mm55 k", k), tt(frm(fb, family = bernoulli(), data = dk)))
}
set.seed(5)
d <- data.frame(x = runif(50, 0, 1))
d$y <- 0.5 * d$x + rnorm(50, 0, 0.2)
fg <- bf(y ~ Vm * x / (K + x), Vm + K ~ 1, nl = TRUE)
row("mmlin default", tt(frm(fg, data = d)))
row("mmlin start", tt(frm(fg, data = d, start = list(beta = c(1, 1)))))
m <- do.call(rbind, calls$rows)
cat(sprintf(paste0("FARCOST calls %d | as called total %.2f s, mean %.4f s",
                   " | cold mean %.4f s, max %.4f s\n"), NROW(m),
            sum(m[, 1]), mean(m[, 1]), mean(m[, 2]), max(m[, 2])))
cat("DONE\n")
