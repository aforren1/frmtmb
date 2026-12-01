# Lane slopecenter, route (b): what autoscale_route_b() decides on one
# out-of-sample design and seed (traced in this session only).
# Usage: Rscript dev/slopecenter-rbdbg.R <design> <seed>
a <- commandArgs(TRUE)
.libPaths(c("C:/Users/adf44/source/r/wt-slopecenter-lib",
            "C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
source("dev/slopecenter-designs.R")
ds <- designs[[a[1]]]
d <- ds$data(as.integer(a[2]))
trace("autoscale_route_b", where = ns, print = FALSE,
      tracer = quote(cat("route_b called; converged", pre$converged,
                         "pre-fit code", pre$fit$opt$convergence, "sound",
                         ns$autoscale_fit_sound(pre$fit),
                         "opt obj", opt$objective, "\n")),
      exit = quote({
        r <- returnValue()
        if (is.null(r)) {
          cat("  route_b: NULL; fs", if (exists("fs")) fs, "noise",
              if (exists("noise")) noise, "gain", if (exists("gain")) gain,
              "\n")
        } else {
          cat("  route_b: reported at the pre-fit; noise",
              r$prefit_point$noise, "gain", r$prefit_point$gain, "\n")
        }
      }))
w <- character(0)
f <- withCallingHandlers(frm(ds$form, data = d, family = ds$family),
  warning = function(x) {
    w <<- c(w, substr(conditionMessage(x), 1, 120))
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
cat("conv", f$opt$convergence, f$opt$message, "route b:",
    !is.null(f$opt$prefit_point), "\n")
for (x in w) cat("WARN:", x, "\n")
