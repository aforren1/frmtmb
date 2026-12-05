# Lane ordbeta: roxygenise a package of the worktree.
# Usage: Rscript dev/ordbeta-roxy.R <pkgdir>
.libPaths(c("C:/Users/adf44/source/r/wt-ordbeta-lib",
            "C:/Users/adf44/source/r/uplib-r87",
            "C:/Users/adf44/source/r/rellib-r25",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
pkg <- commandArgs(TRUE)[[1L]]
roxygen2::roxygenise(pkg)
cat("ROXY DONE", pkg, "\n")
