# Lane gpby (round of 2026-12-03), item 2: the grid of backlog "gp(by = g)
# fits stop silently short", from dev/reviews/gp-rv-scope2.R (data of the
# gsigma grid: seed 74000 + 31 seed + n, five curves, n 40 and 80), on one
# arm. Per row: the default fit ("lane"), its code and warnings, the best
# of 10 theta starts per gp() block ("ref", sd 0.3 and 3 by length scale
# 0.1, 0.3, 1, 3, 8, which bypasses the start scan, so it is the same
# number on both arms), and the wall time of the default fit.
# Classes:
#   byc   bf(y ~ g + gp(x, by = g))                 gaussian
#   by    bf(y ~ g + gp(x, by = g), sigma ~ z)      gaussian
#   twoc  bf(y ~ gp(x) + gp(x2))                    gaussian
#   two   bf(y ~ gp(x) + gp(x2), sigma ~ z)         gaussian
#   byp   bf(y ~ g + gp(x, by = g))                 poisson, log mean f/2 + 1
#   Rscript dev/gpby-r87-scope.R <arm> <classes comma> <seeds R expr>
args <- commandArgs(TRUE)
arm <- args[1]
libs <- switch(arm,
  after = c("C:/Users/adf44/source/r/wt-gpby-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25"),
  before = c("C:/Users/adf44/source/r/uplib-r87",
             "C:/Users/adf44/source/r/rellib-r25"))
.libPaths(c(libs, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("ARM", arm, "| frmtmb", format(packageVersion("frmtmb")), "at",
    find.package("frmtmb"), "\n")
classes <- strsplit(args[2], ",")[[1]]
seeds <- eval(parse(text = args[3]))
fitq <- function(...) {
  w <- character(0)
  f <- withCallingHandlers(tryCatch(frm(...), error = function(e) e),
    warning = function(c) {
      w <<- c(w, class(c)[1]); invokeRestart("muffleWarning")
    },
    message = function(c) invokeRestart("muffleMessage"))
  list(fit = f, warn = w)
}
curves <- list(mix = function(x) 2 * sin(3 * x) + 0.5 * x,
               wig = function(x) sin(7 * x) + 0.2 * x,
               two = function(x) sin(x) + 0.4 * sin(10 * x),
               smooth = function(x) sin(x),
               step = function(x) 2 * (x > 5) - 1)
mk <- function(cl, x, f, n) {
  z <- rnorm(n)
  e <- 0.02 * rnorm(n)
  switch(cl,
    byc = {
      g <- factor(sample(c("a", "b"), n, TRUE))
      list(d = data.frame(x = x, z = z, g = g, y = f(x) + e),
           fo = bf(y ~ g + gp(x, by = g)), fam = gaussian())
    },
    by = {
      g <- factor(sample(c("a", "b"), n, TRUE))
      list(d = data.frame(x = x, z = z, g = g, y = f(x) + e),
           fo = bf(y ~ g + gp(x, by = g), sigma ~ z), fam = gaussian())
    },
    twoc = {
      x2 <- round(runif(n, 0, 10), 4)
      list(d = data.frame(x = x, x2 = x2, z = z,
                          y = f(x) + 0.5 * cos(x2) + e),
           fo = bf(y ~ gp(x) + gp(x2)), fam = gaussian())
    },
    two = {
      x2 <- round(runif(n, 0, 10), 4)
      list(d = data.frame(x = x, x2 = x2, z = z,
                          y = f(x) + 0.5 * cos(x2) + e),
           fo = bf(y ~ gp(x) + gp(x2), sigma ~ z), fam = gaussian())
    },
    byp = {
      g <- factor(sample(c("a", "b"), n, TRUE))
      list(d = data.frame(x = x, z = z, g = g,
                          y = rpois(n, exp(f(x) / 2 + 1))),
           fo = bf(y ~ g + gp(x, by = g)), fam = poisson())
    })
}
for (cl in classes) for (seed in seeds) for (cn in names(curves)) {
  for (n in c(40L, 80L)) {
    set.seed(74000 + seed * 31 + n)
    x <- sort(round(runif(n, 0, 10), 4))
    m <- mk(cl, x, curves[[cn]], n)
    t0 <- proc.time()[[3]]
    rl <- fitq(m$fo, data = m$d, family = m$fam)
    el <- proc.time()[[3]] - t0
    if (inherits(rl$fit, "error")) {
      cat(sprintf("SCOPE %s %s %d %d ERROR %s\n", cl, cn, n, seed,
                  substr(conditionMessage(rl$fit), 1, 100)))
      next
    }
    ll <- as.numeric(logLik(rl$fit))
    th0 <- rl$fit$estimates$theta
    ref <- -Inf
    for (rho0 in c(0.1, 0.3, 1, 3, 8)) for (sd0 in c(0.3, 3)) {
      th <- th0
      for (b in rl$fit$frame$re_blocks) {
        if (b$covstruct %in% c("gp", "hsgp")) {
          th[b$theta_idx[1]] <- log(sd0)
          th[b$theta_idx[-1]] <- log(rho0)
        }
      }
      r2 <- fitq(m$fo, data = m$d, family = m$fam,
                 start = list(theta = th))
      if (inherits(r2$fit, "error")) next
      v <- as.numeric(logLik(r2$fit))
      if (is.finite(v) && v > ref) ref <- v
    }
    cat(sprintf(paste("SCOPE %s %s %d %d | lane %.6f conv %d w [%s]",
                      "| ref %.6f | wall %.2f\n"),
                cl, cn, n, seed, ll, rl$fit$opt$convergence,
                paste(rl$warn, collapse = ","), ref, el))
    flush.console()
  }
}
cat("DONE\n")
