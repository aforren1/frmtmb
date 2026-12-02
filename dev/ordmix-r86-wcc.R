# Lane ordmix (round of 2026-11-30), backlog 5653, second construction:
# test-ordinal-mixture.R's weighted cum_cum data (omx_wdata(), n = 500),
# seeds 3 and 8, frmtmb_control(starts = 0), weights 1 and 1/500 (the
# short check of 2026-11-18, dev/reviews/ordstarts-short-p11.R). Per fit:
# the per-unit logLik, code, and the warnings at the fit and summary().
#   Rscript dev/ordmix-r86-wcc.R <arm> <out.txt>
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
wdata <- function(seed, n, w) {
  set.seed(seed)
  x <- rnorm(n)
  cls <- rbinom(n, 1, 0.4)
  lat <- ifelse(cls == 1, 1.5 * x + 1, -0.8 * x - 1) + rlogis(n)
  data.frame(x = x, y = 1L + (lat > -1.5) + (lat > 0) + (lat > 1.5), w = w)
}
grabw <- function(expr) {
  w <- character()
  v <- withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, conditionMessage(x))
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
  list(v = v, w = w)
}
for (seed in c(3, 8)) {
  for (wv in c(1, 1 / 500)) {
    r <- grabw(frm(bf(y | weights(w) ~ x),
                   family = mixture(cumulative(), cumulative()),
                   data = wdata(seed, 500, wv),
                   control = frmtmb_control(starts = 0)))
    s <- grabw(summary(r$v))
    cat(sprintf("seed %d w %-6g | ll/w %.6f code %d iters %s | fit: %s | summary: %s\n",
                seed, wv, as.numeric(logLik(r$v)) / wv,
                r$v$opt$convergence, r$v$opt$iterations %||% NA,
                paste(substr(r$w, 1, 90), collapse = " || "),
                paste(substr(s$w, 1, 90), collapse = " || ")))
  }
}
cat("DONE\n")
sink()
