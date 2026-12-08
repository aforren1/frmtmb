# roxygenise core (or the package directory given) with the lane's libraries
source("C:/Users/adf44/source/r/frmtmb-wt-compoisk/dev/compoisk-libs.R")
args <- commandArgs(TRUE)
pkg <- if (length(args)) args[1] else compoisk_wt
roxygen2::roxygenise(pkg)
