# Where the time of a slow fuzz model goes: the fit with the start check
# off and on. Rscript dev/prune-slow.R <lib> <plan seed> <row> <starts>
a <- commandArgs(TRUE)
.libPaths(c(a[1], "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
fz <- new.env(parent = globalenv()); sys.source("tests/testthat/helper-fuzz.R", envir = fz)
sp <- as.list(fz$fuzz_plan(seed = as.integer(a[2]), size = 300L)[as.integer(a[3]), ])
d <- fz$fuzz_data(sp); ma <- fz$fuzz_mode_args(sp); ctl <- eval(parse(text = ma$control))
if (a[4] == "0") ctl$starts <- 0
t0 <- proc.time()[[3]]
f <- suppressMessages(suppressWarnings(frm(eval(parse(text = fz$fuzz_bf_text(sp))), data = d, REML = ma$reml == "TRUE",
  quadrature = ma$quad == "TRUE", control = ctl)))
cat("SLOW", a[2], a[3], "starts", a[4], "n", nrow(d), "npar", length(f$opt$par), "sec", round(proc.time()[[3]] - t0, 1),
  "ll", format(as.numeric(logLik(f)), digits = 9), "evals", f$opt$evaluations, "check sec", if (a[4] != "0") round(unlist(f$cache$cert_starts$seconds), 1), "\n")
