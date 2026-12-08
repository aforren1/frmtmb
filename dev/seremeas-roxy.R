# Lane seremeas: roxygenise core (or an extension) of the worktree.
#   Rscript dev/seremeas-roxy.R [path]
a <- commandArgs(trailingOnly = TRUE)
path <- if (length(a)) a[1] else "C:/Users/adf44/source/r/frmtmb-wt-seremeas"
.libPaths(c("C:/Users/adf44/source/r/wt-seremeas-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
roxygen2::roxygenise(path)
cat("ROXY done", path, "\n")
