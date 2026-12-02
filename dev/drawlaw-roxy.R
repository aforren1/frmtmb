# Lane drawlaw: roxygenise a package directory with the lane library first.
# Usage: Rscript dev/drawlaw-roxy.R <package dir>
.libPaths(c(Sys.getenv("DRAWLAW_LIB",
                   "C:/Users/adf44/source/r/wt-drawlaw-lib"),
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
roxygen2::roxygenise(commandArgs(TRUE)[1])
