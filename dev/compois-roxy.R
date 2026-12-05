# Lane compois: roxygenise core (or the package named in the first
# argument) with the lane's library first.
#   Rscript dev/compois-roxy.R [path]
source("C:/Users/adf44/source/r/frmtmb-wt-compois/dev/compois-libs.R")
args <- commandArgs(TRUE)
path <- if (length(args)) args[1] else "C:/Users/adf44/source/r/frmtmb-wt-compois"
roxygen2::roxygenise(path)
cat("DONE roxy", path, "\n")
