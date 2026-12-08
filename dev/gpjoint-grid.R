# Lane gpjoint (round of 2026-12-05): the 660-row grid of backlog "Fits
# with two or more exact gp() blocks still stop silently short", rebuilt
# from lane gpby's scripts at c5198119 (dev/gpby-r87-mgrid.R,
# dev/gpby-r87-scope.R, dev/reviews/gpby-rv-grid.R), on one arm.
# Per row: the default fit's logLik, code, warning classes, wall time and
# theta; with ref = 1 the reference too, the best of theta starts per
# gp() block, which bypass the start scan:
#   lane set at n 40 and 80: dev/gpby-r87-scope.R's (sd 0.3 and 3 by
#     length scale 0.1, 0.3, 1, 3, 8)
#   otherwise dev/gpby-r87-mgrid.R's (length scale 0.1, 0.3, 1, 3, 8 at
#     sd 1; an iso = FALSE block takes every pair of 0.1, 0.3, 1, 3, 8 by
#     0.3, 3, 30)
# Row sets:
#   lane  dev/gpby-r87-scope.R's data (seed 74000 + 31 seed + n)
#   rv    dev/reviews/gpby-rv-grid.R's data (seed 91000 + 37 seed + n)
#   Rscript dev/gpjoint-grid.R <arm base|lane> <set> <classes> <seeds> <ns>
#     <ref 0|1>
args <- commandArgs(TRUE)
arm <- args[1]
set <- args[2]
classes <- strsplit(args[3], ",")[[1]]
seeds <- eval(parse(text = args[4]))
nns <- eval(parse(text = args[5]))
do_ref <- identical(args[6], "1")
libs <- switch(arm,
  base = "C:/Users/adf44/source/r/rellib-r27",
  lane = c("C:/Users/adf44/source/r/wt-gpjoint-lib",
           "C:/Users/adf44/source/r/rellib-r27"))
.libPaths(c(libs, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("ARM", arm, "| frmtmb", format(packageVersion("frmtmb")), "at",
    find.package("frmtmb"), "| brms", format(packageVersion("brms")), "\n")
source("dev/gpjoint-data.R")
fitq <- function(...) {
  w <- character(0)
  t0 <- proc.time()[[3]]
  f <- withCallingHandlers(tryCatch(frm(...), error = function(e) e),
    warning = function(c) {
      w <<- c(w, class(c)[1]); invokeRestart("muffleWarning")
    },
    message = function(c) invokeRestart("muffleMessage"))
  list(fit = f, warn = unique(w), el = proc.time()[[3]] - t0)
}
ref_starts <- function(f0, scope) {
  bks <- Filter(function(b) b$covstruct %in% c("gp", "hsgp"),
                f0$frame$re_blocks)
  out <- list()
  if (scope) {
    for (rho0 in c(0.1, 0.3, 1, 3, 8)) for (sd0 in c(0.3, 3)) {
      th <- f0$estimates$theta
      for (b in bks) {
        th[b$theta_idx[1]] <- log(sd0)
        th[b$theta_idx[-1]] <- log(rho0)
      }
      out[[length(out) + 1L]] <- th
    }
    return(out)
  }
  aniso <- any(vapply(bks, function(b) length(b$theta_idx) > 2L, NA))
  grid <- if (aniso) {
    expand.grid(r1 = c(0.1, 0.3, 1, 3, 8), r2 = c(0.3, 3, 30))
  } else data.frame(r1 = c(0.1, 0.3, 1, 3, 8), r2 = NA)
  for (i in seq_len(nrow(grid))) {
    th <- f0$estimates$theta
    for (b in bks) {
      li <- b$theta_idx[-1]
      th[b$theta_idx[1]] <- 0
      th[li] <- log(if (length(li) > 1L) c(grid$r1[i], grid$r2[i],
                                          rep(1, length(li) - 2L))[
                                            seq_along(li)] else grid$r1[i])
    }
    out[[length(out) + 1L]] <- th
  }
  out
}
for (cl in classes) for (seed in seeds) for (cn in names(gpj_curves)) {
  for (n in nns) {
    m <- gpj_row(set, cl, cn, n, seed)
    r <- fitq(m$fo, data = m$d, family = m$fam)
    if (inherits(r$fit, "error")) {
      cat(sprintf("GRID %s %s %s %d %d ERROR %s\n", set, cl, cn, n, seed,
                  gsub("\n", " ", substr(conditionMessage(r$fit), 1, 120))))
      next
    }
    ll <- as.numeric(logLik(r$fit))
    cat(sprintf("GRID %s %s %s %d %d | ll %.6f c%d [%s] %.2f | theta %s\n",
                set, cl, cn, n, seed, ll, r$fit$opt$convergence,
                paste(r$warn, collapse = ","), r$el,
                paste(sprintf("%.5f", r$fit$estimates$theta),
                      collapse = " ")))
    if (do_ref) {
      ref <- -Inf
      rth <- NULL
      t0 <- proc.time()[[3]]
      for (th in ref_starts(r$fit, set == "lane" && n < 160)) {
        r2 <- fitq(m$fo, data = m$d, family = m$fam,
                   start = list(theta = th))
        if (inherits(r2$fit, "error")) next
        v <- as.numeric(logLik(r2$fit))
        if (is.finite(v) && v > ref) {
          ref <- v
          rth <- r2$fit$estimates$theta
        }
      }
      cat(sprintf("REF %s %s %s %d %d | ref %.6f %.2f | theta %s\n",
                  set, cl, cn, n, seed, ref, proc.time()[[3]] - t0,
                  paste(sprintf("%.5f", rth), collapse = " ")))
    }
    flush.console()
  }
}
cat("GRID DONE\n")
