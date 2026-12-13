# Lane dsynth: look at the spec's random-effect terms of two cases (a
# probe for dev/dsynth-gate.R). No fit.
source("C:/Users/adf44/source/r/frmtmb-wt-dsynth/dev/dsynth-lib.R")
for (id in c("c-gau-rs-a", "c-gau-ri-a", "d-slope-grbyz")) {
  cs <- fc_load_cases(id)[[1]]
  d <- fc_draw_data(cs, 0)
  sp <- cs$fit(d, dry_run = "spec")
  cat("==", id, "class", class(sp), "names", paste(names(sp), collapse = ","), "\n")
  r1 <- sp$responses[[1]]
  re <- r1$dpars$mu$re
  cat("n re", length(re), "\n")
  str(re, max.level = 2, vec.len = 3)
}
