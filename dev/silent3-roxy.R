# Roxygenise core and the extensions this lane changes, with the lane's
# library first, so that roxygen loads the lane's core.
lib <- "C:/Users/adf44/source/r/wt-silent3-lib"
.libPaths(c(lib, "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
wt <- "C:/Users/adf44/source/r/frmtmb-wt-silent3"
args <- commandArgs(trailingOnly = TRUE)
pk <- if (length(args)) args[1] else "core"
path <- if (pk == "core") wt else file.path(wt, "extensions", pk)
cat("roxygenise", path, "\n")
roxygen2::roxygenise(path)
