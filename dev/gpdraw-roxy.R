# Lane gpdraw: roxygenise the worktree's core with the lane's library path.
.libPaths(c("C:/Users/adf44/source/r/wt-gpdraw-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
roxygen2::roxygenise("C:/Users/adf44/source/r/frmtmb-wt-gpdraw")
cat("ROXY DONE\n")
