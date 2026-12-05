# Lane gpby (round of 2026-12-03): roxygenise core, or an extension.
#   Rscript dev/gpby-r87-roxy.R [path]
.libPaths(c("C:/Users/adf44/source/r/wt-gpby-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
p <- commandArgs(TRUE)[1]
if (is.na(p)) p <- "C:/Users/adf44/source/r/frmtmb-wt-gpby"
roxygen2::roxygenise(p)
cat("ROXY DONE", p, "\n")
