# Review of lane gpby: the byiso rows the lane build leaves short. Is the
# short stop the by-levels' shared noise (the fixed mechanism) or the
# anisotropic start? Per row (gpby-rv-grid.R data): the by-model on the build,
# the same data as one gp(x, x2, iso = FALSE) (the data do not depend on g),
# each with a reference of theta starts that set the two length scales apart.
#   Rscript dev/reviews/gpby-rv-iso.R <arm> <rows class:curve:n:seed,...>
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
cat("ARM", arm, "| frmtmb at", find.package("frmtmb"), "\n")
ex <- parse("dev/reviews/gpby-rv-grid.R")
for (e in ex) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) &&
      as.character(e[[2]]) %in% c("curves", "mk")) eval(e, globalenv())
}
q <- function(...) suppressWarnings(suppressMessages(frm(...)))
refit <- function(fo, d, f0) {
  best <- -Inf
  for (r1 in c(0.1, 0.3, 1, 3, 8)) for (r2 in c(0.3, 3, 30)) {
    th <- f0$estimates$theta
    for (bk in f0$frame$re_blocks) {
      if (bk$covstruct %in% c("gp", "hsgp")) {
        th[bk$theta_idx[1]] <- 0
        li <- bk$theta_idx[-1]
        th[li] <- log(c(r1, r2))[seq_along(li)]
      }
    }
    f2 <- tryCatch(q(fo, data = d, start = list(theta = th)),
                   error = function(e) NULL)
    if (!is.null(f2)) best <- max(best, as.numeric(logLik(f2)))
  }
  best
}
for (r in strsplit(strsplit(args[2], ",")[[1]], ":")) {
  cl <- r[1]; cn <- r[2]; n <- as.integer(r[3]); seed <- as.integer(r[4])
  set.seed(91000 + seed * 37 + n)
  x <- sort(round(runif(n, 0, 10), 4))
  m <- mk(cl, x, curves[[cn]], n)
  fb <- q(m$fo, data = m$d)
  f1fo <- bf(y ~ gp(x, x2, iso = FALSE))
  f1 <- q(f1fo, data = m$d)
  cat(sprintf("ISO %s %s %d %d | by: ll %.6f ref %.6f | single: ll %.6f ref %.6f\n",
              cl, cn, n, seed, as.numeric(logLik(fb)), refit(m$fo, m$d, fb),
              as.numeric(logLik(f1)), refit(f1fo, m$d, f1)))
  cat("   by theta", sprintf("%.3f", fb$estimates$theta), "\n")
  cat("   single theta", sprintf("%.3f", f1$estimates$theta), "\n")
  flush.console()
}
cat("ISO DONE\n")
