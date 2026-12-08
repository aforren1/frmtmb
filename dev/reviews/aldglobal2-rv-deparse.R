# Reviewer of lane aldglobal2: how deparse() prints the search's small
# constants, to target them in aldglobal2-rv-knobs3.R.
lib_arg <- "lane"
setwd("C:/Users/adf44/source/r/frmtmb-wt-aldglobal2")
source("dev/aldglobal2-common.R")
src <- deparse(get("ald_qmodel_search", ns), control = "all")
cat(grep("1e-0|cosang <", src, value = TRUE), sep = "\n")
