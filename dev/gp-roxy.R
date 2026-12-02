# Lane gp: roxygenise one package tree. Args: path
.libPaths(c("C:/Users/adf44/source/r/wt-gp-lib", "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
roxygen2::roxygenise(commandArgs(TRUE)[1])
