# Lane slopes2: the F arm of two dev/slopes2-p1.R runs where its warnings
# or log-likelihood moved. Usage: Rscript dev/slopes2-p1f.R b a
a <- commandArgs(TRUE)
rd <- function(f) utils::read.delim(f, quote = "", comment.char = "")
b <- rd(a[1]); l <- rd(a[2])
i <- b$w_F != l$w_F | abs(b$ll_F - l$ll_F) > 1e-9
print(data.frame(design = b$design, seed = b$seed, llF_b = b$ll_F,
                 llF_a = l$ll_F, best = pmax(b$ll_T, l$ll_T), wF_b = b$w_F,
                 wF_a = l$w_F, wt_b = substr(b$wt_F, 1, 60),
                 wt_a = substr(l$wt_F, 1, 60))[i, ])
