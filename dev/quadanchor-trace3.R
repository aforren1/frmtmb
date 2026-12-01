# Lane quadanchor, fix round 3: trace one sweep fit (dev/quadanchor-probe.R
# case and k) with verbose = TRUE: each escape_stationary() call's input
# and output, each quad_settle() call, and each score() of the rule's
# escape. After dev/reviews/quadanchor-short2-trace2.R.
#   Rscript dev/quadanchor-trace3.R <lib|X> <case> <k> [form]
# form: "asis" (default) or a form of dev/quadanchor-dens-forms.R put in
# place of pnorm_log_tape().
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] == "lib") "C:/Users/adf44/source/r/wt-quadanchor-lib" else
  paste0("C:/Users/adf44/source/r/wt-quadanchor-", a[1]),
  "C:/Users/adf44/source/r/rellib-r23",
  "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
if (length(a) > 3 && a[4] != "asis") {
  forms <- list()
  source("dev/quadanchor-dens-forms.R", local = TRUE)
  unlockBinding("pnorm_log_tape", ns)
  assign("pnorm_log_tape", forms[[a[4]]], ns)
}
src <- readLines("dev/quadanchor-probe.R")
eval(parse(text = src[grep("^sn <- ", src):(grep("^m <- make", src) - 1L)]))
m <- make(a[2])
d <- m$d
d$y <- d$y * (1 + 2e-15 * as.integer(a[3]))
ia <- function(p) grep("betad", names(p))[-1]
ap <- function(p) paste(format(p[ia(p)], digits = 6), collapse = ",")
es1 <- get("escape_stationary", ns)
unlockBinding("escape_stationary", ns)
assign("escape_stationary", function(obj, opt, frame, control, bounds,
                                     par_units = NULL, verbose = 0L,
                                     tally = NULL, score = NULL,
                                     hold = NULL) {
  if (is.function(score)) {
    s0 <- score
    score <- function(par) {
      v <- s0(par)
      cat(sprintf("  SCORE alpha %s value %.6f\n", ap(par), v))
      v
    }
  }
  r <- es1(obj, opt, frame, control, bounds, par_units, verbose, tally,
           score, hold)
  cat(sprintf("ESCAPE in alpha %s obj %.6f -> alpha %s obj %.6f code %d esc %s\n",
              ap(opt$par), opt$objective, ap(r$par), r$objective,
              r$convergence, paste(names(r$stationary_escape),
                                   format(r$stationary_escape, digits = 4),
                                   collapse = " ")))
  r
}, ns)
qs1 <- get("quad_settle", ns)
unlockBinding("quad_settle", ns)
assign("quad_settle", function(obj, opt, ...) {
  r <- qs1(obj, opt, ...)
  cat(sprintf("SETTLE in alpha %s obj %.6f -> alpha %s obj %.6f code %s\n",
              ap(opt$par), opt$objective, ap(r$opt$par), r$opt$objective,
              format(r$opt$convergence)))
  r
}, ns)
f <- suppressWarnings(frm(m$fo, family = skew_normal(), data = d,
                          quadrature = TRUE, start = list(betad = m$start),
                          verbose = TRUE))
cat(sprintf("FINAL alpha %s ll %.6f code %d\n", ap(f$opt$par),
            as.numeric(logLik(f)), f$opt$convergence))
cat("END\n")
