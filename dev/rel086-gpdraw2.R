# Merge step 3, second pass (dev/rel086-gpdraw.R found no gp() fit the
# narrowing reaches in 9): design "small" over seeds 4 to 40. Does a gp()
# fit whose draw check fires take the draw law's new path (narrowing, the pool), and
# what does predict(ndraws = 4000) cost? One library per process.
#   Rscript dev/rel086-gpdraw2.R <lib>
# <lib>: C:/Users/adf44/source/r/rellib-r25 (merged) or rellib-r24 (0.85.0).
args <- commandArgs(trailingOnly = TRUE)
lib <- args[[1]]
.libPaths(c(lib, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "frmtmb",
    as.character(packageVersion("frmtmb")), "\n")

said <- function(expr) {
  cls <- character(0)
  val <- withCallingHandlers(expr,
    message = function(m) {
      cls <<- c(cls, paste0("M:", class(m)[1L]))
      invokeRestart("muffleMessage")
    },
    warning = function(w) {
      cls <<- c(cls, paste0("W:", class(w)[1L]))
      invokeRestart("muffleWarning")
    })
  list(value = val, said = cls)
}

designs <- list(
  # a field on few rows beside a group term: weakly identified sds
  small = function(seed) {
    set.seed(seed)
    x <- sort(stats::runif(30, 0, 10))
    g <- factor(rep(1:6, each = 5))
    y <- sin(x) + stats::rnorm(6, 0, 0.5)[g] + stats::rnorm(30, 0, 0.3)
    list(fo = bf(y ~ gp(x) + (1 | g)), data = data.frame(x, g, y),
         family = gaussian())
  },
  # poisson field on 40 positions
  pois = function(seed) {
    set.seed(seed)
    x <- sort(stats::runif(40, 0, 10))
    y <- stats::rpois(40, exp(0.5 + 0.6 * sin(x)))
    list(fo = bf(y ~ gp(x)), data = data.frame(x, y), family = poisson())
  },
  # the field beside a predictor of sigma (the profile start's class)
  sigz = function(seed) {
    set.seed(seed)
    x <- sort(stats::runif(40, 0, 10))
    z <- stats::rnorm(40)
    y <- sin(x) + stats::rnorm(40, 0, exp(-1 + 0.4 * z))
    list(fo = bf(y ~ gp(x), sigma ~ z), data = data.frame(x, z, y),
         family = gaussian())
  })

for (nm in "small") {
  for (seed in 4:40) {
    d <- designs[[nm]](seed)
    f <- said(frm(d$fo, data = d$data, family = d$family))
    fit <- f$value
    t0 <- proc.time()[["elapsed"]]
    set.seed(11)
    p <- tryCatch(said(predict(fit, ndraws = 4000)),
                  error = function(e) list(value = NULL,
                                           said = paste0("E:",
                                             conditionMessage(e))))
    t1 <- proc.time()[["elapsed"]] - t0
    pool <- is.environment(fit$cache) && !is.null(fit$cache[["draw_pool"]])
    est <- if (!is.null(p$value)) {
      signif(mean(as.matrix(p$value)[, 1L]), 6)
    } else NA
    cat(sprintf("GPDRAW %s seed %d code %s | fit: %s | predict %.2f s pool %s | %s | mean1 %s\n",
                nm, seed, fit$opt$convergence,
                paste(unique(f$said), collapse = ","), t1, pool,
                paste(unique(p$said), collapse = ","), est))
  }
}
cat("GPDRAW END\n")
