# Lane nlpole: run one of lane nlband's scripts (or its reviews') on this
# lane's arms. The script's own setup line, source("dev/nlband-common.R"),
# is replaced by dev/nlpole-common.R, whose arm variable is NLPOLE_ARM
# (before = rellib-r23, after = the lane's library first).
#   NLPOLE_ARM=before|after Rscript dev/nlpole-run-nlband.R <script> [args]
argv <- commandArgs(trailingOnly = TRUE)
script <- argv[1]
rest <- argv[-1]
source("dev/nlpole-common.R")
lines <- readLines(script)
lines <- sub('^source[(]"dev/nlband-common.R"[)]', "invisible(NULL)", lines)
commandArgs <- function(trailingOnly = FALSE) rest
eval(parse(text = lines), envir = globalenv())
