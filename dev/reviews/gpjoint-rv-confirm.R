# Reviewer of lane gpjoint: rows the 20-nat stop leaves short, fitted
# plainly (no injection, no instrumentation) on one build, with the data
# drawn exactly as gpjoint-rv-prof3.R draws them (lines 38-105 of it are
# sourced). Also each row's best of theta starts.
#   Rscript gpjoint-rv-confirm.R <arm base|lane> <rows cl:cn:n:seed,...>
args <- commandArgs(TRUE)
arm <- args[1]
libs <- switch(arm,
  base = "C:/Users/adf44/source/r/rellib-r27",
  lane = c("C:/Users/adf44/source/r/wt-gpjoint-lib",
           "C:/Users/adf44/source/r/rellib-r27"))
.libPaths(c(libs, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("ARM", arm, "| frmtmb", format(packageVersion("frmtmb")), "at",
    find.package("frmtmb"), "| brms", format(packageVersion("brms")), "\n")
src <- readLines("dev/reviews/gpjoint-rv-prof3.R")
eval(parse(text = src[38:105]))
for (key in strsplit(args[2], ",")[[1]]) {
  r <- strsplit(key, ":")[[1]]
  m <- mk(r[1], r[2], as.integer(r[3]), as.integer(r[4]))
  w <- character(0)
  t0 <- proc.time()[[3]]
  f <- withCallingHandlers(frm(m$fo, data = m$d, family = m$fam),
    warning = function(c) {
      w <<- c(w, class(c)[1]); invokeRestart("muffleWarning")
    }, message = function(c) invokeRestart("muffleMessage"))
  el <- proc.time()[[3]] - t0
  ref <- -Inf
  for (ls in c(0.05, 0.1, 0.2, 0.3, 0.5, 1, 2, 4)) {
    th <- f$estimates$theta
    th[2] <- log(ls)
    g <- tryCatch(suppressWarnings(frm(m$fo, data = m$d, family = m$fam,
                                       start = list(theta = th))),
                  error = function(e) NULL)
    if (!is.null(g)) ref <- max(ref, as.numeric(logLik(g)))
  }
  cat(sprintf("CONFIRM %s %s | ll %.6f c%d [%s] %.2f | ref %.6f | gap %.4f\n",
              arm, gsub(":", " ", key), as.numeric(logLik(f)),
              f$opt$convergence, paste(unique(w), collapse = ","), el, ref,
              ref - as.numeric(logLik(f))))
}
cat("CONFIRM DONE\n")
