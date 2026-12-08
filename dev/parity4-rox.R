# roxygenise the worktree (core, or the package path given)
args <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-parity4-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
path <- if (length(args)) args[1] else "C:/Users/adf44/source/r/frmtmb-wt-parity4"
roxygen2::roxygenise(path)
cat("ROX DONE", path, "\n")
