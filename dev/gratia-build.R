# Lane gratia: roxygenise core in the worktree, against the lane's
# library first, so the man pages match the edited roxygen.
.libPaths(c("C:/Users/adf44/source/r/wt-gratia-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
roxygen2::roxygenise("C:/Users/adf44/source/r/frmtmb-wt-gratia")
