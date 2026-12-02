# Lane ordmix, backlog 5597, second step: at the point where
# dev/ordmix-r86-nan.R saw the NaN gradient (saved rds), which parameter
# makes the Laplace gradient non-finite? The same model is built with a
# one-iteration fit (its objective is the one the failed fit had); then
# the gradient at the saved point with each group-sd parameter (theta)
# moved back toward 0 one at a time.
#   Rscript dev/ordmix-r86-nan2.R <family> <re> <n> <G> <seed>
args <- commandArgs(trailingOnly = TRUE)
famname <- args[1]
re <- args[2]
nobs <- as.integer(args[3])
G <- as.integer(args[4])
seed <- as.integer(args[5])
.libPaths(c("C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
r <- readRDS(sprintf("dev/ordmix-r86-out/nan-%s-%s-%d-%d.rds", famname, re,
                     nobs, seed))
form <- switch(re,
  int = bf(y ~ x + z + (1 | g)),
  slope = bf(y ~ x + z + (1 + x | g)))
fam <- switch(famname,
  cum_cum = mixture(cumulative(), cumulative()),
  cum_sratio = mixture(cumulative(), sratio()))
f <- suppressWarnings(suppressMessages(frm(form, family = fam, data = r$data,
  control = frmtmb_control(optCtrl = list(iter.max = 1, eval.max = 2),
                           starts = 0, check_se = "ignore"))))
p <- r$p
obj <- f$obj
stopifnot(identical(names(obj$par), names(p)))
show <- function(lbl, pp) {
  v <- obj$fn(pp)
  g <- obj$gr(pp)
  cat(sprintf("%-38s fn %.6f | non-finite gradient entries %d | max |g| %.3g\n",
              lbl, v, sum(!is.finite(g)), max(abs(g[is.finite(g)]))))
}
show("saved point", p)
th <- which(names(p) == "theta")
for (i in th) {
  for (v in c(-200, -100, -50, -30, -10)) {
    pp <- p
    pp[i] <- v
    show(sprintf("theta[%d] (%.1f) set to %g", match(i, th), p[i], v), pp)
  }
}
# the other extreme coordinates moved toward the data's scale
big <- which(abs(p) > 20 & names(p) != "theta")
cat("coordinates above 20 in size besides theta:",
    paste(names(p)[big], round(p[big], 1), collapse = "; "), "\n")
pp <- p
pp[th[p[th] < -20]] <- -10
show("every theta below -20 set to -10", pp)
cat("DONE\n")
