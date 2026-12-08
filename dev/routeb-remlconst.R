# Lane routeb: the REML criterion of a route (b) fit on the user's tape
# against the pre-fit's (centered) criterion at the same point, beside
# log |det A| of the integrated beta's map, on the proportional-slope
# design under REML, both forms. Usage: Rscript dev/routeb-remlconst.R <lib|r28>
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] == "lib") "C:/Users/adf44/source/r/wt-routeb-lib",
            "C:/Users/adf44/source/r/rellib-r28",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("arm", a[1], "frmtmb", as.character(packageVersion("frmtmb")), "lib:",
    dirname(find.package("frmtmb")), "\n")
source("dev/routeb-designs.R")
for (fo in c("y ~ 1 + (1 + x | g)", "y ~ x + (1 + x | g)")) for (seed in 1:5) {
  d <- bnd_data(seed)
  f <- suppressWarnings(suppressMessages(frm(as.formula(fo), data = d,
                                              REML = TRUE)))
  ct <- ns$centered_tape(f)
  cv <- as.numeric(ct$obj$fn(ct$pc))
  ld <- if (is.null(ct$A)) 0 else log(abs(det(ct$A)))
  cat(sprintf("%s seed %d rb %s%s | reported %.9f centered %.9f | reported - centered %.3e | log|det A| %.6f\n",
              fo, seed, !is.null(f$opt$prefit_point),
              if (isTRUE(f$opt$prefit_point$boundary)) "B" else "",
              f$opt$objective, cv, f$opt$objective - cv, ld))
}
cat("END\n")
