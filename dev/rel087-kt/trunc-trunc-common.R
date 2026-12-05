# Lane trunc (round of 2026-12-03): the library arms every probe reads.
# TRUNC_ARM = "lane" (default): the lane's build, brms 2.24.0;
# "base": frmtmb 0.86.0 (rellib-r25) with brms 2.24.0;
# "b223": frmtmb 0.86.0 with brms 2.23.0 (the user library's).
wt <- "C:/Users/adf44/source/r/frmtmb-wt-rel087"
arm <- Sys.getenv("TRUNC_ARM", "lane")
libs <- c(lane = "C:/Users/adf44/source/r/rellib-r26",
          up = "C:/Users/adf44/source/r/uplib-r87",
          base = "C:/Users/adf44/source/r/rellib-r25",
          user = "C:/Users/adf44/AppData/Local/R/win-library/4.6")
.libPaths(switch(arm,
                 lane = libs[c("lane", "up", "user")],
                 base = libs[c("base", "up", "user")],
                 b223 = libs[c("base", "user")],
                 stop("unknown TRUNC_ARM ", arm)))
Sys.setenv(R_MAKEVARS_USER = "C:/Users/adf44/Documents/.R/Makevars.win",
           FRMTMB_STAN_CACHE = file.path(wt, "dev/stan-cache"),
           NOT_CRAN = "true")
suppressPackageStartupMessages({
  library(testthat)
  library(frmtmb)
})
cat(sprintf("ARM %s | frmtmb %s at %s | brms %s at %s\n", arm,
            packageVersion("frmtmb"), dirname(find.package("frmtmb")),
            packageVersion("brms"), dirname(find.package("brms"))))
# the test helpers in an environment under frmtmb's namespace, so that
# the internals they call resolve, attached for the probe
trunc_helpers <- function(h = c("helper-warnings.R", "helper-brms.R",
                                "helper-brms-methods.R")) {
  E <- new.env(parent = asNamespace("frmtmb"))
  for (f in h) sys.source(file.path(wt, "tests/testthat", f), envir = E)
  attach(E, name = "trunc_helpers", warn.conflicts = FALSE)
  invisible(E)
}
