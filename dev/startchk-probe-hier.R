# Lane startchk: why route B no longer keeps habit_hier's refit (fit_20 in
# vignettes/habit.Rmd) on the final build. Runs the vignette's code up to
# fit_20 and prints what cert_starts_irregular() found and fit_20's cert.
#   bash dev/fitcorpus/rscript.sh dev/startchk-probe-hier.R
.libPaths(c("C:/Users/adf44/source/r/wt-startchk-lib", "C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("RTMB", as.character(packageVersion("RTMB")), "frmtmb",
    as.character(packageVersion("frmtmb")), "\n")
ns <- asNamespace("frmtmb")
suppressMessages(trace("cert_starts_irregular", where = ns, print = FALSE,
  exit = quote({
    cat("IRREGULAR why:", paste(returnValue(), collapse = "; "), "\n")
    cat("  conv_classes:", paste(fb$cache$conv_classes, collapse = ","),
        " code:", fb$opt$convergence, fb$opt$message,
        " pdHess:", fb$cache$sdr$pdHess, " objective:", format(fb$opt$objective, digits = 12), "\n")
  })))
src <- tempfile(fileext = ".R")
knitr::purl("vignettes/habit.Rmd", output = src, quiet = TRUE, documentation = 0)
code <- readLines(src)
stop_at <- grep("^fit_20 <-", code)[1]
code <- code[seq_len(stop_at)]
owd <- setwd("vignettes")
t0 <- proc.time()[["elapsed"]]
eval(parse(text = code), envir = globalenv())
setwd(owd)
cat("seconds", round(proc.time()[["elapsed"]] - t0, 1), "\n")
cat("fit_20 objective", format(fit_20$opt$objective, digits = 12), "\n")
print(fit_20$cert$level)
print(fit_20$cert$reasons)
ev <- fit_20$cert$evidence$starts
print(ev[setdiff(names(ev), "runs")])
cat("PROBE HIER DONE\n")
