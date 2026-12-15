# Lane startchk: roxygenise core with the lane's libraries first.
.libPaths(c("C:/Users/adf44/source/r/wt-startchk-lib",
            "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
roxygen2::roxygenise("C:/Users/adf44/source/r/frmtmb-wt-startchk")
cat("ROXY DONE\n")
