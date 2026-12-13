# Review of the flat fix: test-se-limit.R's asym_laplace() fixture, the
# one fit of the 11 files the final build still flags. Every condition
# it raises, the certificate, the natural and the design readings.
#   Rscript dev/rel089-flatfix/review/probe4.R
.libPaths(c("C:/Users/adf44/source/r/rellib-r30",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
cat("lib:", find.package("frmtmb"), format(packageVersion("frmtmb")), "\n")
source("dev/fitcorpus/lib.R")
set.seed(5)
d <- data.frame(x = stats::rnorm(100))
d$y <- 1 + 0.5 * d$x + stats::rnorm(100)
cap <- fc_capture(frm(y ~ x, data = d, family = asym_laplace()))
f <- cap$value
cat("warnings:\n"); print(cap$wcls); print(cap$wmsg)
cat("messages:\n"); print(cap$mcls); print(cap$mmsg)
cat("level:", f$cert$level, "\n")
str(lapply(f$cert$reasons, function(r) r[c("level", "pars")]))
str(f$cert$evidence$flat)
cat("par:", names(f$opt$par), "\n", f$opt$par, "\n")
H <- f$obj$he(f$opt$par)
cat("AD Hessian:\n"); print(H)
print(ns$cert_flat_read(H)[c("run", "ratio", "flat", "asym")])
cat("SE:\n"); print(suppressWarnings(sqrt(diag(vcov(f, full = TRUE)))))
cat("se_lost:\n"); print(ns$sdr_of(f)$se_lost)
cat("PROBE4 DONE\n")
