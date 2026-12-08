# Lane slopes2, item 5785: one short fit in detail. The F and T fits'
# parameters, VarCorr, and the user's objective along the segment
# between them (is the F point a separate local maximum?).
# Usage: Rscript dev/slopes2-p2.R <lib|base> <design> <seed>
a <- commandArgs(TRUE)
.libPaths(c(if (a[1] == "lib") "C:/Users/adf44/source/r/wt-slopes2-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", as.character(packageVersion("frmtmb")),
    "lib:", dirname(find.package("frmtmb")), "\n")
source("dev/slopes2-designs.R")
ds <- designs[[a[2]]]
d <- ds$data(as.integer(a[3]))
fF <- frm(ds$form, data = d, family = ds$family,
          control = frmtmb_control(autoscale = FALSE))
fT <- frm(ds$form, data = d, family = ds$family,
          control = frmtmb_control(autoscale = TRUE))
print(rbind(F = fF$opt$par, T = fT$opt$par))
cat("ll F", logLik(fF), "T", logLik(fT), "conv", fF$opt$convergence,
    fF$opt$message, "\n")
print(VarCorr(fF))
print(VarCorr(fT))
cat("x summary\n"); print(summary(d$x))
s <- seq(0, 1, by = 0.05)
v <- vapply(s, function(t) fF$obj$fn((1 - t) * fF$opt$par + t * fT$opt$par), 0)
print(cbind(t = s, nll = v - v[1]))
# the plain fit's start
cat("start par\n"); print(fF$obj$par)
