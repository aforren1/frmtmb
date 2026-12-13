# Lane nestq: the alpha = 0 arm of dev/nestq-dstarts-nest.R on the lane's
# build under three variants of the fix (temporary options read by the
# lane build only):
#   full    : escape on the Laplace objective before anchoring, and the
#             rule's escape scored and kept only where the rule anchored
#             at its end gains (then re-settled)
#   noLap   : without the Laplace escape (the rule's escape decides)
#   guard   : without the Laplace escape and without the score (the guard
#             alone)
# Run: NESTQ_LIB=C:/Users/adf44/source/r/wt-nestq-lib Rscript dev/nestq-variants.R
nestq_lib <- Sys.getenv("NESTQ_LIB")
.libPaths(c(if (nzchar(nestq_lib)) nestq_lib,
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
src <- readLines("dev/nestq-dstarts-nest.R")
eval(parse(text = src[grep("^sim <- ", src):(grep("^cat\\(\"\\\\n== 5 data", src) - 1)]))
seeds <- as.integer(strsplit(Sys.getenv("NESTQ_SEEDS", "20261209,20261210,20261211,20261212,20261213"), ",")[[1]])
vars <- strsplit(Sys.getenv("NESTQ_VARIANTS", "full,noLap,guard"), ",")[[1]]
set_variant <- function(v) {
  options(nestq.lapesc = v == "full", nestq.score = v != "guard")
}
for (seed in seeds) {
  d <- sim(seed)
  for (v in vars) {
    set_variant(v)
    r <- run(d, start0(d))
    x <- row(v, r, d)
    cat(sprintf("seed %d %-6s rounds=%s code=%d alpha=%.5g obj=%.7f true=%.7f true-obj=%+.5f %.1fs esc=%s\n",
                seed, v, x$rounds, x$code, x$alpha, x$obj, x$true, x$true - x$obj, x$sec,
                paste(names(r$fit$opt$stationary_escape),
                      format(r$fit$opt$stationary_escape, digits = 4), sep = "=", collapse = " ")))
    for (w in x$warn) cat("           warning", w, "\n")
  }
}
options(nestq.lapesc = NULL, nestq.score = NULL)
cat("done\n")
