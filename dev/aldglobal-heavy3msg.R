# Lane aldglobal, fix round 2, item S3: the local warning of the review's
# heavyE seed 3 (dev/reviews/aldglobal-review-scale.R's design).
#   Rscript dev/aldglobal-heavy3msg.R
lib_arg <- "lane"
source("dev/aldglobal-common.R")
src <- readLines("dev/reviews/aldglobal-review-scale.R")
i0 <- grep("^mk <- function", src); i1 <- grep("^res <- NULL", src) - 1
eval(parse(text = src[i0:i1]))
m <- mk("heavyE", 3)
r <- cap(frm(m$fo, family = asym_laplace(), data = m$d))
cat("code", r$v$opt$convergence, "\n")
for (i in seq_along(r$w)) if (r$wc[i] == "frmtmb_ald_local") cat(r$w[i], "\n")
cat("DONE\n")
