# Lane flat: is the fn_same FALSE of dev/flat-accept.R the check's doing,
# or two evaluations of a Laplace objective from different inner starts?
# On the draws where it read FALSE: the state before and after
# cert_flat_check() (identical()), and fn evaluated twice with no check
# between.
#   Rscript dev/flat-state.R > dev/flat-state.log
wt <- "C:/Users/adf44/source/r/frmtmb-wt-flat"
setwd(wt)
source("dev/flat-corpus/lib.R")
fc_root <- function() file.path(wt, "dev/flat-corpus")
.libPaths(c("C:/Users/adf44/source/r/wt-flat-lib",
            "C:/Users/adf44/source/r/rellib-r29",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
cat("frmtmb", format(packageVersion("frmtmb")), "at", find.package("frmtmb"), "\n")
ns <- asNamespace("frmtmb")
for (x in list(c("d-slope-grbyz", 2), c("d-slope-prior", 2),
               c("d-slope-smooth-flat", 5))) {
  cs <- fc_load_cases(x[1])[[1]]
  fit <- fc_capture(cs$fit(fc_draw_data(cs, as.integer(x[2]))))$value
  p <- as.numeric(fit$opt$par)
  s0 <- ns$obj_state_save(fit$obj)
  r <- ns$cert_flat_check(fit)
  s1 <- ns$obj_state_save(fit$obj)
  f1 <- fit$obj$fn(p)
  f2 <- fit$obj$fn(p)
  ns$obj_state_restore(fit$obj, s0)
  f3 <- fit$obj$fn(p)
  cat(sprintf("%s %s state identical after check: %s; fn twice: %.17g %.17g same %s; fn from the saved state again %.17g same as first %s\n",
              x[1], x[2], identical(s0, s1), f1, f2, identical(f1, f2), f3,
              identical(f1, f3)))
}
