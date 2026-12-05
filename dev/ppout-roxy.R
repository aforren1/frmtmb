# Lane ppout: roxygenise core or an extension of the lane worktree.
# Usage: Rscript dev/ppout-roxy.R <path>
.libPaths(c("C:/Users/adf44/source/r/wt-ppout-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
a <- commandArgs(trailingOnly = TRUE)
roxygen2::roxygenise(a[1])
cat("ROXY DONE", a[1], "\n")
