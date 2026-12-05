# Library arms for lane compois (round of 2026-12-03). Source this at the
# top of every compois probe. COMPOIS_ARM selects the arm:
#   "after"  (default) the lane's library, then brms 2.24.0, the base build
#   "before" frmtmb 0.86.0 with brms 2.24.0
#   "brms223" frmtmb 0.86.0 with brms 2.23.0
compois_arm <- Sys.getenv("COMPOIS_ARM", "after")
compois_lib <- "C:/Users/adf44/source/r/wt-compois-lib"
up_lib <- "C:/Users/adf44/source/r/uplib-r87"
rel_lib <- "C:/Users/adf44/source/r/rellib-r25"
user_lib <- "C:/Users/adf44/AppData/Local/R/win-library/4.6"
.libPaths(switch(compois_arm,
  after = c(compois_lib, up_lib, rel_lib, user_lib),
  before = c(up_lib, rel_lib, user_lib),
  brms223 = c(rel_lib, user_lib)))
Sys.setenv(R_MAKEVARS_USER = "C:/Users/adf44/Documents/.R/Makevars.win",
           FRMTMB_STAN_CACHE =
             "C:/Users/adf44/source/r/frmtmb-wt-compois/dev/stan-cache")
compois_header <- function() {
  v <- function(p) tryCatch(format(packageVersion(p)), error = function(e) "-")
  cat(sprintf("arm: %s | brms %s | frmtmb %s (%s) | RTMB %s | TMB %s\n",
              compois_arm, v("brms"), v("frmtmb"),
              tryCatch(dirname(find.package("frmtmb")), error = function(e) "-"),
              v("RTMB"), v("TMB")))
}
