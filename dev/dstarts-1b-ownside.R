# Lane dstarts, phase 1b punch round 1: d-nl-pole-ownside reaches the
# reference when nl_basis_descent or nl_fit_off_saddle is switched off.
# Is it one interaction through nl_pole_escape's choice? Draw 0, one arm
# per process: the path switched off (ds_disable()), then the 54 paths
# traced (dev/dstarts-1b-lib.R); prints the outcome and what the
# nonlinear restarts did.
#   Rscript dev/dstarts-1b-ownside.R <arm: none | nl_basis_descent | nl_fit_off_saddle>
arm <- commandArgs(TRUE)[1]
source("dev/dstarts-1b-lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
if (arm != "none") ds_disable(arm)
tr <- ds_trace_install()
cs <- ds_wrap_fit(fc_load_cases("d-nl-pole-ownside")[[1]])
ref <- read_ref(cs$id)
ds_reset()
r <- ds_run(cs, 0L, ref)
cat(sprintf("arm %s: outcome %s, gap %.6g, objective %.10f\n", arm,
            r$outcome, r$gap, r$fn_fit))
t <- strsplit(ds_trace_string(), ";", fixed = TRUE)[[1]]
keep <- grepl("^(nl_|newton|restart_result|optimize_obj)", t)
cat("  calls/acted/gain/sec:", paste(t[keep], collapse = "; "), "\n")
