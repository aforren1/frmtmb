# Reviewer of lane gp, 6390: refit() starts warm from the fit's estimates and
# skips the profile start. On the gsigma rows (seed 74000 + 31 seed + n, n 40
# and 80), a new response y2 = f(x) + 0.02 N(0, 1) (drawn after the data),
# refit(fit, newresp = y2) against a cold frm() on y2 (which runs the
# profile). REFSHORT where the refit is below the cold fit by more than 1e-3,
# silent = code 0, no warning. Args: seeds (R expr)
args <- commandArgs(TRUE)
seeds <- eval(parse(text = args[1]))
.libPaths(c("C:/Users/adf44/source/r/wt-gp-lib", "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), as.character(packageVersion("frmtmb")), "\n")
fitq <- function(expr) {
  w <- character(0)
  f <- withCallingHandlers(tryCatch(expr, error = function(e) e),
    warning = function(c) { w <<- c(w, class(c)[1]); invokeRestart("muffleWarning") },
    message = function(c) invokeRestart("muffleMessage"))
  list(fit = f, warn = w)
}
curves <- list(mix = function(x) 2 * sin(3 * x) + 0.5 * x,
               wig = function(x) sin(7 * x) + 0.2 * x,
               two = function(x) sin(x) + 0.4 * sin(10 * x),
               smooth = function(x) sin(x), step = function(x) 2 * (x > 5) - 1)
fo <- bf(y ~ gp(x), sigma ~ z)
for (seed in seeds) for (cn in names(curves)) for (n in c(40L, 80L)) {
  set.seed(74000 + seed * 31 + n)
  x <- sort(round(runif(n, 0, 10), 4))
  d <- data.frame(x = x, z = rnorm(n), y = curves[[cn]](x) + 0.02 * rnorm(n))
  y2 <- curves[[cn]](x) + 0.02 * rnorm(n)
  f0 <- fitq(frm(fo, data = d, family = gaussian()))$fit
  if (inherits(f0, "error")) next
  r <- fitq(refit(f0, newresp = y2))
  d2 <- d; d2$y <- y2
  cold <- fitq(frm(fo, data = d2, family = gaussian()))
  if (inherits(r$fit, "error") || inherits(cold$fit, "error")) { cat("REFIT ERROR", cn, n, seed, "\n"); next }
  lr <- as.numeric(logLik(r$fit)); lc <- as.numeric(logLik(cold$fit))
  sil <- identical(r$fit$opt$convergence, 0L) && !length(r$warn)
  cat(sprintf("REFIT %s %d %d | refit %.6f cold %.6f d %.3e | refit sil %d w [%s] | cold w [%s]%s\n",
              cn, n, seed, lr, lc, lr - lc, sil, paste(r$warn, collapse = ","),
              paste(cold$warn, collapse = ","),
              if (lr < lc - 1e-3) "  REFSHORT" else ""))
  flush.console()
}
cat("DONE\n")
