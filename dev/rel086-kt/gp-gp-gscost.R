# Lane gp, 6390: the gsigma grid's default fits on the lane build, two arms
# in one process, the order alternating row by row: "lane" as built, and
# "base" with gp_profile_applies() mocked to FALSE (the profile start off,
# every other step the lane's, which on this grid is 0.84.0's route).
# Per row and arm: log-likelihood, code, warning classes, wall time.
# Args: seeds (R expr) [reps per arm, default 1]
args <- commandArgs(TRUE)
seeds <- eval(parse(text = args[1]))
reps <- if (length(args) > 1) as.integer(args[2]) else 1L
.libPaths(c("C:/Users/adf44/source/r/rellib-r25", "C:/Users/adf44/source/r/rellib-r24",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), as.character(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
real <- ns$gp_profile_applies
put <- function(f) {
  unlockBinding("gp_profile_applies", ns)
  assign("gp_profile_applies", f, envir = ns)
  lockBinding("gp_profile_applies", ns)
}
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
row <- 0L
for (seed in seeds) for (cn in names(curves)) for (n in c(40L, 80L, 160L)) {
  set.seed(74000 + seed * 31 + n)
  x <- sort(round(runif(n, 0, 10), 4))
  d <- data.frame(x = x, z = rnorm(n), y = curves[[cn]](x) + 0.02 * rnorm(n))
  row <- row + 1L
  arms <- if (row %% 2L) c("lane", "base") else c("base", "lane")
  res <- list()
  for (a in arms) {
    put(if (a == "base") function(frame) FALSE else real)
    el <- numeric(0)
    for (r in seq_len(reps)) {
      t0 <- proc.time()[[3]]
      q <- fitq(fo, data = d, family = gaussian())
      el <- c(el, proc.time()[[3]] - t0)
    }
    put(real)
    res[[a]] <- list(q = q, el = min(el))
  }
  for (a in c("lane", "base")) {
    f <- res[[a]]$q$fit
    if (inherits(f, "error")) {
      cat(sprintf("GSC %s %s %d %d ERROR %s\n", a, cn, n, seed,
                  substr(conditionMessage(f), 1, 80)))
      next
    }
    cat(sprintf("GSC %s %s %d %d ll %.6f conv %d w [%s] wall %.2f th %s\n", a, cn, n,
                seed, as.numeric(logLik(f)), f$opt$convergence,
                paste(res[[a]]$q$warn, collapse = ","), res[[a]]$el,
                paste(signif(f$estimates$theta, 5), collapse = ",")))
  }
  flush.console()
}
cat("DONE\n")
