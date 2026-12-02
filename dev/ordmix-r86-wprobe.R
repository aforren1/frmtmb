# Lane ordmix (round of 2026-11-30), backlog 5653: is nlminb's stop under
# constant weights a matter of the objective's scale? cum_sratio without
# random effects, n = 1000, seed 2 (data of dev/reviews/ordstarts-short-p10.R).
# From one start, plain stats::nlminb() on:
#   W1    the objective at weights 1;
#   Wc    the objective at weights c (c = 1/1000, 10);
#   Wc/c  the objective at weights c divided by c, the scale of W1.
# If Wc/c retraces W1 while Wc does not, the stop moves with the scale the
# optimizer sees, not with the model. Starts: the fit's own start (obj$par
# of the starts = 0 fit, the template frm() optimizes from) and the swapped
# start of mixture_ord_swap_starts().
#   Rscript dev/ordmix-r86-wprobe.R <arm> <out.txt>
args <- commandArgs(trailingOnly = TRUE)
arm <- args[1]
libs <- c("C:/Users/adf44/source/r/rellib-r23",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "lane") libs <- c("C:/Users/adf44/source/r/wt-ordmix-lib", libs)
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
sink(args[2], split = TRUE)
cat("lib:", find.package("frmtmb"), as.character(packageVersion("frmtmb")),
    "\n")
ns <- asNamespace("frmtmb")
set.seed(2)
n <- 1000
d <- data.frame(x = rnorm(n), z = rnorm(n))
cls <- rbinom(n, 1, 0.4)
lat <- ifelse(cls == 1, 1.5 * d$x + 1, -0.8 * d$x - 1) + rlogis(n)
d$y <- 1L + (lat > -1 + 0.1 * d$z) + (lat > 0) + (lat > 1 - 0.1 * d$z)
q <- function(e) suppressWarnings(suppressMessages(e))
fam <- mixture(cumulative(), sratio())
fits <- list()
for (w in c(1, 1 / 1000, 10)) {
  d$w <- w
  a0 <- q(frm(bf(y | weights(w) ~ x + z), family = fam, data = d,
              control = frmtmb_control(starts = 0)))
  D <- q(frm(bf(y | weights(w) ~ x + z), family = fam, data = d))
  fits[[as.character(w)]] <- a0
  ms <- D$opt$mixture_starts
  cat(sprintf("frm w %-6g | starts=0 ll/w %.6f code %d (%s) | default ll/w %.6f code %d swapped %s\n",
              w, as.numeric(logLik(a0)) / w, a0$opt$convergence,
              a0$opt$message, as.numeric(logLik(D)) / w, D$opt$convergence,
              if (is.null(ms)) NA else ms[["swapped"]]))
}
ctl <- list(iter.max = 1000, eval.max = 1000)
run <- function(obj, start, s) {
  o <- nlminb(start, function(p) obj$fn(p) / s, function(p) obj$gr(p) / s,
              control = ctl)
  o
}
a1 <- fits[["1"]]
starts <- list(template = a1$obj$par,
               swapped = ns$mixture_ord_swap_starts(a1, "y")[[1]]$par)
for (sn in names(starts)) {
  st <- starts[[sn]]
  o1 <- run(a1$obj, st, 1)
  cat(sprintf("\nstart %s | W1: -obj %.6f iters %d evals %d (%s)\n", sn,
              -o1$objective, o1$iterations, o1$evaluations[["function"]],
              o1$message))
  for (w in c(1 / 1000, 10)) {
    ob <- fits[[as.character(w)]]$obj
    oc <- run(ob, st, 1)
    os <- run(ob, st, w)
    cat(sprintf("  w %-6g | Wc: -obj/w %.6f iters %d (%s) max|dpar - W1| %.3g\n",
                w, -oc$objective / w, oc$iterations, oc$message,
                max(abs(oc$par - o1$par))))
    cat(sprintf("  w %-6g | Wc/c: -obj %.6f iters %d (%s) max|dpar - W1| %.3g\n",
                w, -os$objective, os$iterations, os$message,
                max(abs(os$par - o1$par))))
  }
}
cat("DONE\n")
sink()
