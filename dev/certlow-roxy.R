args <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-certlow-lib",
            "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
wt <- "C:/Users/adf44/source/r/frmtmb-wt-certlow"
path <- if (length(args)) file.path(wt, args[1]) else wt
roxygen2::roxygenise(path)
