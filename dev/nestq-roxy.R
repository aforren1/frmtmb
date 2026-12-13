# Lane nestq: roxygenise core in the worktree against the lane's build.
.libPaths(c("C:/Users/adf44/source/r/wt-nestq-lib",
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
roxygen2::roxygenise("C:/Users/adf44/source/r/frmtmb-wt-nestq")
cat("roxygenised\n")
