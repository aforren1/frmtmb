# Reviewer of lane gpjoint: does the installed lane build hold the
# worktree's R/gp-start.R, R/fit.R and R/sugar.R functions?
.libPaths(c("C:/Users/adf44/source/r/wt-gpjoint-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), "at", find.package("frmtmb"),
    "| brms", format(packageVersion("brms")), "\n")
ns <- asNamespace("frmtmb")
wt <- "C:/Users/adf44/source/r/frmtmb-wt-gpjoint"
for (f in c("R/gp-start.R", "R/fit.R", "R/sugar.R", "R/gp-by.R")) {
  e <- new.env(parent = ns)
  sys.source(file.path(wt, f), envir = e, keep.source = FALSE)
  nd <- 0L; nn <- 0L
  for (nm in ls(e, all.names = TRUE)) {
    a <- e[[nm]]; b <- ns[[nm]]
    nn <- nn + 1L
    if (is.function(a)) {
      same <- identical(deparse(a), deparse(b))
    } else same <- identical(a, b)
    if (!same) { nd <- nd + 1L; cat("  DIFF", f, nm, "\n") }
  }
  cat("VERIFY", f, "objects", nn, "differing", nd, "\n")
}
cat("gp_profile_drop", ns$gp_profile_drop, "\n")
