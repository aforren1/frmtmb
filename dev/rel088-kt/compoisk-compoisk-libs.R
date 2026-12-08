# Library arms for lane compoisk (round of 2026-12-05). Source this at
# the top of every compoisk probe. COMPOISK_ARM selects the arm:
#   "after"  (default) the lane's library, then the base build, then user
#   "before" the base build (frmtmb 0.87.1 at 259949fc), then user
compoisk_arm <- Sys.getenv("COMPOISK_ARM", "after")
compoisk_wt <- "C:/Users/adf44/source/r/frmtmb-wt-compoisk"
compoisk_lib <- "C:/Users/adf44/source/r/rellib-r28"
rel_lib <- "C:/Users/adf44/source/r/rellib-r27"
user_lib <- "C:/Users/adf44/AppData/Local/R/win-library/4.6"
.libPaths(switch(compoisk_arm,
  after = c(compoisk_lib, user_lib),
  before = c(rel_lib, user_lib)))
Sys.setenv(R_MAKEVARS_USER = "C:/Users/adf44/Documents/.R/Makevars.win",
           FRMTMB_STAN_CACHE = "C:/Users/adf44/source/r/frmtmb-wt-rel088/dev/stan-cache")
compoisk_header <- function() {
  v <- function(p) tryCatch(format(packageVersion(p)), error = function(e) "-")
  cat(sprintf("arm: %s | brms %s | frmtmb %s (%s) | RTMB %s | TMB %s | Rmpfr %s\n",
              compoisk_arm, v("brms"), v("frmtmb"),
              tryCatch(dirname(find.package("frmtmb")), error = function(e) "-"),
              v("RTMB"), v("TMB"), v("Rmpfr")))
}
