# Lane smallsilent: roxygenise core (or an extension given as the
# argument, relative to the worktree).
#   Rscript dev/smallsilent-roxy.R [extensions/<pkg>]
a <- commandArgs(trailingOnly = TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-smallsilent-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
wt <- "C:/Users/adf44/source/r/frmtmb-wt-smallsilent"
roxygen2::roxygenise(if (length(a)) file.path(wt, a[1]) else wt)
