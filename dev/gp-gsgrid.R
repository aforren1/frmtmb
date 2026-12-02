# Lane gp, 6390: the gsigma grid of dev/gpstop-ng.R, bf(y ~ gp(x), sigma ~ z),
# five curves by n 40, 80, 160 by seeds. Per row: the default fit, and the
# best of 15 theta starts (sd 0.3, 1.5, 6 by length scale 0.1, 0.3, 1, 3, 8)
# as the reference ("best"; "bestc" the best at code 0 with no warning).
# Same data as gpstop-ng.R (seed 74000 + 31 seed + n).
# Args: arm (base|lane) seeds (R expression) [ref 0/1]
args <- commandArgs(TRUE)
arm <- args[1]
seeds <- eval(parse(text = args[2]))
ref <- if (length(args) > 2) as.integer(args[3]) else 1L
libs <- c("C:/Users/adf44/source/r/rellib-r23",
          "C:/Users/adf44/AppData/Local/R/win-library/4.6")
if (arm == "lane") libs <- c("C:/Users/adf44/source/r/wt-gp-lib", libs)
.libPaths(libs)
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), as.character(packageVersion("frmtmb")),
    "arm", arm, "\n")
fitq <- function(...) {
  w <- character(0)
  f <- withCallingHandlers(tryCatch(frm(...), error = function(e) e),
    warning = function(c) { w <<- c(w, class(c)[1]); invokeRestart("muffleWarning") },
    message = function(c) invokeRestart("muffleMessage"))
  list(fit = f, warn = w)
}
curves <- list(mix = function(x) 2 * sin(3 * x) + 0.5 * x,
               wig = function(x) sin(7 * x) + 0.2 * x,
               two = function(x) sin(x) + 0.4 * sin(10 * x),
               smooth = function(x) sin(x), step = function(x) 2 * (x > 5) - 1)
fo <- bf(y ~ gp(x), sigma ~ z)
for (seed in seeds) for (cn in names(curves)) for (n in c(40L, 80L, 160L)) {
  set.seed(74000 + seed * 31 + n)
  x <- sort(round(runif(n, 0, 10), 4))
  d <- data.frame(x = x, z = rnorm(n), y = curves[[cn]](x) + 0.02 * rnorm(n))
  t0 <- proc.time()[[3]]
  r <- fitq(fo, data = d, family = gaussian())
  el <- proc.time()[[3]] - t0
  if (inherits(r$fit, "error")) {
    cat(sprintf("GSG %s %s %d %d ERROR %s\n", arm, cn, n, seed,
                substr(conditionMessage(r$fit), 1, 100)))
    next
  }
  ll0 <- as.numeric(logLik(r$fit)); th0 <- r$fit$estimates$theta
  best <- ll0; bestc <- ll0; bth <- th0
  if (ref) for (rho0 in c(0.1, 0.3, 1, 3, 8)) for (sd0 in c(0.3, 1.5, 6)) {
    th <- c(log(sd0), log(rho0))
    r2 <- fitq(fo, data = d, family = gaussian(), start = list(theta = th))
    if (inherits(r2$fit, "error")) next
    v <- as.numeric(logLik(r2$fit))
    if (is.finite(v) && v > best) { best <- v; bth <- r2$fit$estimates$theta }
    if (is.finite(v) && r2$fit$opt$convergence == 0 && !length(r2$warn) &&
          v > bestc) bestc <- v
  }
  cat(sprintf(paste("GSG %s %s %d %d gap %.3e gapc %.3e conv %d w %d [%s] ll %.6f",
                    "best %.6f bestc %.6f wall %.2f th %s bth %s\n"),
              arm, cn, n, seed, ll0 - best, ll0 - bestc, r$fit$opt$convergence,
              length(r$warn), paste(r$warn, collapse = ","), ll0, best, bestc, el,
              paste(signif(th0, 5), collapse = ","),
              paste(signif(bth, 5), collapse = ",")))
  flush.console()
}
cat("DONE\n")
