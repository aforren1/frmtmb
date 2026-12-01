# Lane quadanchor, fix round 3: what each form of pnorm_log_tape() costs
# on its own tape, and what its pieces cost. A tape of n = 20000 values of
# w (normal, sd 3: inside the clamp, where a fit's rows are), its forward
# pass and its gradient (reverse pass), timed over <reps> repetitions;
# the minimum of 5 blocks.
#   Rscript dev/quadanchor-dens-ops.R <reps> <form...>
a <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-quadanchor-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
reps <- as.integer(a[1])
forms <- list(asis = get("pnorm_log_tape", asNamespace("frmtmb")),
              plain = function(w) RTMB::pnorm(w, log.p = TRUE))
source("dev/quadanchor-dens-forms.R", local = TRUE)
# pieces, each summed with the plain pnorm so the tape has one output
pc <- 1000
forms$p_abs2 <- function(w) {
  RTMB::pnorm(w, log.p = TRUE) + 0.5 * ((w + pc) - abs(w + pc)) +
    0.5 * ((w - pc) + abs(w - pc))
}
forms$p_log1p <- function(w) RTMB::pnorm(w, log.p = TRUE) + log1p(w * w)
forms$p_log <- function(w) RTMB::pnorm(w, log.p = TRUE) + log(1 + w * w)
forms$p_div <- function(w) RTMB::pnorm(w, log.p = TRUE) + 1 / (1 + w * w)
forms$p_arith <- function(w) {
  RTMB::pnorm(w, log.p = TRUE) + ((w + 1) * (w - 2) + w * 3 - 4) * 0.5
}
set.seed(3)
x <- stats::rnorm(20000, 0, 3)
for (v in a[-1]) {
  fn <- forms[[v]]
  F <- RTMB::MakeTape(function(w) sum(fn(w)), x)
  G <- F$jacfun()
  tf <- tg <- numeric(5)
  for (b in 1:5) {
    t0 <- proc.time()[["elapsed"]]
    for (i in seq_len(reps)) s <- F(x + i * 1e-9)
    tf[b] <- proc.time()[["elapsed"]] - t0
    t0 <- proc.time()[["elapsed"]]
    for (i in seq_len(reps)) s <- G(x + i * 1e-9)
    tg[b] <- proc.time()[["elapsed"]] - t0
  }
  nl <- length(utils::capture.output(RTMB::MakeTape(function(w) fn(w),
                                                    0)$print()))
  cat(sprintf(paste0("OPS %-10s per row: forward %6.1f ns, gradient %6.1f",
                     " ns; tape lines %d\n"),
              v, 1e9 * min(tf) / reps / length(x),
              1e9 * min(tg) / reps / length(x), nl))
}
cat("END\n")
