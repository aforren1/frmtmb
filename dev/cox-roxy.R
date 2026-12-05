# Lane cox: roxygenise one package directory against the lane's libraries.
#   Rscript dev/cox-roxy.R <package dir>
.libPaths(c("C:/Users/adf44/source/r/wt-cox-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
roxygen2::roxygenise(commandArgs(trailingOnly = TRUE)[1])
cat("ROXY DONE\n")
