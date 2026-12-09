# Reviewer, phase 1b item (1): rerun the "sd_up_escape worsens
# d-slope-grbyz" decide (draws 0 to 2), on and off by the lane's own
# ds_disable(), and show why: autoscale_starts()'s acceptance of each
# candidate (objective, warnings against the default's count, sound).
#   Rscript dev/dstarts-rev-1b-grbyz.R
setwd("C:/Users/adf44/source/r/frmtmb-wt-dstarts")
source("dev/dstarts-1b-lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
ns <- asNamespace("frmtmb")
id <- "d-slope-grbyz"
cs <- fc_load_cases(id)[[1]]
ref <- read_ref(id)
# report autoscale_starts()'s inputs to its rule at its exit
suppressMessages(trace("autoscale_starts", where = ns, print = FALSE, exit = quote({
  cls <- function(ws) paste(vapply(ws, function(w) class(w)[1], ""), collapse = ",")
  cat(sprintf("    old: obj %.7f  warnings %d (non-convergence %d) [%s]\n", obj(old),
              length(old$warnings), n_old, cls(old$warnings)))
  for (nm in names(cand)) {
    r <- cand[[nm]]
    snd <- if (!r$error) isTRUE(tryCatch(autoscale_fit_sound(r$value), error = function(e) FALSE)) else NA
    cat(sprintf("    cand %-6s obj %.7f gain %.4f  warnings %d [%s]  sound %s  ok %s\n", nm, obj(r),
                obj(old) - obj(r), length(r$warnings), cls(r$warnings), snd, ok[[nm]]))
  }
})))
for (k in 0:2) {
  cat(sprintf("\n%s draw %d, ON\n", id, k))
  on <- ds_run(cs, k, ref)
  cat(sprintf("  ON  outcome %s gap %.6g\n", on$outcome, on$gap))
  ds_disable("sd_up_escape")
  cat(sprintf("%s draw %d, OFF (sd_up_escape body = NULL)\n", id, k))
  off <- tryCatch(ds_run(cs, k, ref), finally = ds_restore())
  cat(sprintf("  OFF outcome %s gap %.6g\n", off$outcome, off$gap))
}
cat("DONE\n")
