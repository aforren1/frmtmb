# Review of the flat fix: the flat test's cost inside frm(), three arms
# interleaved in one process on the final build (rellib-r30):
#   new  = frm() as installed (the fixed test runs in cert_build());
#   none = frm() with cert_flat_check() stubbed to "did not run";
#   old  = frm() with the before-fix cert_flat_check() in its place.
# One warm-up of each arm, then 5 rounds in rotating order; minimum per
# arm. Ratios new/none and old/none are the test's cost over frm()
# without it, measured directly instead of by subtraction.
#   Rscript dev/rel089-flatfix/review/timing3.R <case-id> <out-dir>
a <- commandArgs(TRUE)
id <- a[1]
out <- a[2]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
.libPaths(c("C:/Users/adf44/source/r/rellib-r30",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
ns <- asNamespace("frmtmb")
old <- new.env(parent = ns)
sys.source("dev/rel089-flatfix/cert-flat-before.R", envir = old)
f_new <- ns$cert_flat_check
f_old <- old$cert_flat_check
f_none <- function(fit, hess = NULL, explained = character(0)) {
  list(run = FALSE, ratio = NA_real_, flat = FALSE, pars = character(0),
       source = NA_character_, coords = NA_character_, seconds = 0)
}
arms <- list(new = f_new, none = f_none, old = f_old)
set_arm <- function(f) {
  unlockBinding("cert_flat_check", ns)
  assign("cert_flat_check", f, envir = ns)
  lockBinding("cert_flat_check", ns)
}
source("dev/fitcorpus/lib.R")
cs <- fc_load_cases(id)[[1]]
for (p in cs$packages) suppressPackageStartupMessages(
  library(p, character.only = TRUE))
d <- fc_draw_data(cs, 0)
sec <- function(expr) {
  t0 <- as.numeric(Sys.time())
  force(expr)
  as.numeric(Sys.time()) - t0
}
lv <- c()
for (nm in names(arms)) {
  set_arm(arms[[nm]])
  r <- fc_capture(cs$fit(d))
  lv[nm] <- if (inherits(r$value, "frmtmb_fit")) r$value$cert$level else "error"
}
T <- matrix(NA_real_, 5, 3, dimnames = list(NULL, names(arms)))
for (r in 1:5) {
  ord <- names(arms)[((seq_along(arms) + r - 2) %% 3) + 1]
  for (nm in ord) {
    set_arm(arms[[nm]])
    T[r, nm] <- sec(fc_capture(cs$fit(d)))
  }
}
set_arm(f_new)
m <- apply(T, 2, min)
row <- data.frame(id = id, new = m["new"], none = m["none"], old = m["old"],
                  lv_new = lv["new"], lv_none = lv["none"], lv_old = lv["old"],
                  row.names = NULL)
fc_write_tsv(row, file.path(out, paste0(id, ".tsv")))
cat(sprintf("%s new/none %.3f old/none %.3f\n", id, m["new"] / m["none"],
            m["old"] / m["none"]))
cat("TIMING3 DONE", id, "\n")
