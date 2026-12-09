# Lane dstarts, phase 1b: debug of the tracer on one corpus case.
source("dev/dstarts-1b-lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
cs <- fc_load_cases("d-nl-pole-four")[[1]]
tr <- ds_trace_install()
d <- fc_draw_data(cs, 0)
ds_reset(); ds_env$on <- TRUE
f <- suppressWarnings(cs$fit(d))
ds_env$on <- FALSE
cat("direct:", ds_trace_string(), "\n")
cs2 <- ds_wrap_fit(cs)
ds_reset()
f <- suppressWarnings(cs2$fit(d))
cat("wrapped:", ds_trace_string(), "\n")
