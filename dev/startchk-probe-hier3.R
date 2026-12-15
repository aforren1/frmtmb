# Lane startchk: the outer parameters of habit_hier's refit (fit_20), saved
# by dev/startchk-probe-hier2.R, to see where the higher point sits.
#   bash dev/fitcorpus/rscript.sh dev/startchk-probe-hier3.R
.libPaths(c("C:/Users/adf44/source/r/wt-startchk-lib", "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
cat("RTMB", as.character(packageVersion("RTMB")), "\n")
r <- readRDS("dev/startchk-out/probe-hier2-refit.rds")
print(r$opt[c("objective", "convergence", "message", "iterations")])
print(r$opt$par, digits = 6)
print(r$estimates$theta, digits = 6)
