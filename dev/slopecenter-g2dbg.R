# Lane slopecenter, fix round 4 (G2): the outer Hessian of a REML fit at a
# year's sd of 0.03 (seed 11): centered or the user tape's, and why.
setwd("C:/Users/adf44/source/r/frmtmb-wt-slopecenter")
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
src <- readLines("dev/reviews/slopecenter-rr3-acc.R")
eval(parse(text = src[grep("^rel <-", src):(grep("if (part == \"A\")", src, fixed = TRUE)[1] - 1L)]))
for (s in c(0.3, 0.03)) {
d <- mk("year", 11, s)
f <- suppressWarnings(frm(y ~ x + (1 + x | g), data = d, REML = TRUE))
h <- ns$fit_outer_hessian(f)
cat("s", s, "centered:", isTRUE(h$centered), "\n")
U <- ns$outer_re_basis(f)
ct <- ns$centered_tape(f)
sobj <- ct$obj
hh <- ns$fd_hessian(ct$pc, function(q) as.numeric(sobj$gr(q)), eps = 1e-3)
Hq <- hh$H
D <- sqrt(pmax(diag(Hq), 0))
ev <- eigen(Hq / outer(D, D), symmetric = TRUE, only.values = TRUE)$values
cat("Hq eigen (normalized):", signif(ev, 3), "\n")
cat("gradient at pc:", signif(as.numeric(sobj$gr(ct$pc)), 3), "\n")
print(signif(Hq, 4))
}
