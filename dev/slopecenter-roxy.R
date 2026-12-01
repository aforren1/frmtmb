# Lane slopecenter: roxygenise core against the lane library.
# Usage: Rscript dev/slopecenter-roxy.R
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
roxygen2::roxygenise("C:/Users/adf44/source/r/frmtmb-wt-slopecenter")
