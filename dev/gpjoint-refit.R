# Lane gpjoint, backlog "refit() does not run the gp() profile start":
# dev/reviews/gp-rv-refit.R (c5198119) on one arm. On the gsigma rows (seed
# 74000 + 31 seed + n, n 40 and 80), a new response y2 = f(x) + 0.02 N(0, 1)
# (drawn after the data), refit(fit, newresp = y2) against a cold frm() on
# y2. REFSHORT where the refit is below the cold fit by more than 1e-3,
# COLDSHORT where the cold fit is below the refit by more than 1e-3; silent
# = code 0, no warning. Wall time of the refit and of the cold fit.
#   Rscript dev/gpjoint-refit.R <arm base|lane> <seeds> [class gsigma|gamma]
args <- commandArgs(TRUE)
arm <- args[1]
seeds <- eval(parse(text = args[2]))
cl <- if (length(args) > 2) args[3] else "gsigma"
libs <- switch(arm,
  base = "C:/Users/adf44/source/r/rellib-r27",
  lane = c("C:/Users/adf44/source/r/wt-gpjoint-lib",
           "C:/Users/adf44/source/r/rellib-r27"))
.libPaths(c(libs, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("ARM", arm, "| frmtmb", format(packageVersion("frmtmb")), "at",
    find.package("frmtmb"), "| class", cl, "\n")
fitq <- function(expr) {
  w <- character(0)
  t0 <- proc.time()[[3]]
  f <- withCallingHandlers(tryCatch(expr, error = function(e) e),
    warning = function(c) {
      w <<- c(w, class(c)[1]); invokeRestart("muffleWarning")
    },
    message = function(c) invokeRestart("muffleMessage"))
  list(fit = f, warn = unique(w), el = proc.time()[[3]] - t0)
}
curves <- list(mix = function(x) 2 * sin(3 * x) + 0.5 * x,
               wig = function(x) sin(7 * x) + 0.2 * x,
               two = function(x) sin(x) + 0.4 * sin(10 * x),
               smooth = function(x) sin(x),
               step = function(x) 2 * (x > 5) - 1)
fo <- if (cl == "gamma") bf(y ~ gp(x), shape ~ z) else bf(y ~ gp(x), sigma ~ z)
fam <- if (cl == "gamma") Gamma(link = "log") else gaussian()
for (seed in seeds) for (cn in names(curves)) for (n in c(40L, 80L)) {
  set.seed(74000 + seed * 31 + n)
  x <- sort(round(runif(n, 0, 10), 4))
  z <- rnorm(n)
  if (cl == "gamma") {
    d <- data.frame(x = x, z = z,
                    y = rgamma(n, 400, 400 / exp(curves[[cn]](x) / 2)))
    y2 <- rgamma(n, 400, 400 / exp(curves[[cn]](x) / 2))
  } else {
    d <- data.frame(x = x, z = z, y = curves[[cn]](x) + 0.02 * rnorm(n))
    y2 <- curves[[cn]](x) + 0.02 * rnorm(n)
  }
  f0 <- fitq(frm(fo, data = d, family = fam))$fit
  if (inherits(f0, "error")) next
  r <- fitq(refit(f0, newresp = y2))
  d2 <- d
  d2$y <- y2
  cold <- fitq(frm(fo, data = d2, family = fam))
  if (inherits(r$fit, "error") || inherits(cold$fit, "error")) {
    cat("REFIT ERROR", cn, n, seed, "\n")
    next
  }
  lr <- as.numeric(logLik(r$fit))
  lc <- as.numeric(logLik(cold$fit))
  sil <- identical(r$fit$opt$convergence, 0L) && !length(r$warn)
  cat(sprintf(paste("REFIT %s %d %d | refit %.6f cold %.6f d %.3e | refit",
                    "c%d sil %d w [%s] | cold c%d w [%s] | wall refit %.2f",
                    "cold %.2f%s\n"),
              cn, n, seed, lr, lc, lr - lc, r$fit$opt$convergence, sil,
              paste(r$warn, collapse = ","), cold$fit$opt$convergence,
              paste(cold$warn, collapse = ","), r$el, cold$el,
              if (lr < lc - 1e-3) "  REFSHORT" else
                if (lc < lr - 1e-3) "  COLDSHORT" else ""))
  flush.console()
}
cat("REFIT DONE\n")
