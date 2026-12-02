# Lane ordmix (round of 2026-11-30): roxygenise core or one extension of
# the worktree. R CMD INSTALL runs after it, from the shell, alone.
#   Rscript dev/ordmix-r86-roxy.R [core | <extension>]
.libPaths(c("C:/Users/adf44/source/r/wt-ordmix-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
a <- commandArgs(TRUE)
if (!length(a)) a <- "core"
wt <- "C:/Users/adf44/source/r/frmtmb-wt-ordmix"
path <- if (identical(a[1], "core")) wt else file.path(wt, "extensions", a[1])
roxygen2::roxygenise(path)
cat("roxygenised", path, "\n")
