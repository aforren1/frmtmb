.libPaths(c("C:/Users/adf44/source/r/wt-runoff-lib",
            "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
args <- commandArgs(TRUE)
path <- if (length(args)) args[[1]] else "C:/Users/adf44/source/r/frmtmb-wt-runoff"
roxygen2::roxygenise(path)
