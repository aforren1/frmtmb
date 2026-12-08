# Lane aldglobal2: roxygenise the worktree's core (or an extension).
#   Rscript dev/aldglobal2-roxy.R [path]
a <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-aldglobal2-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
p <- if (length(a)) a[1] else "C:/Users/adf44/source/r/frmtmb-wt-aldglobal2"
roxygen2::roxygenise(p)
cat("ROXY DONE\n")
