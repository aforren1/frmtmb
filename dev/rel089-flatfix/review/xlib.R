# Review of the flat fix: frm() on one control in one library, for the
# R1 cost against 0.88.0 (rellib-r29) and the final build (rellib-r30).
# One warm-up, then 5 fits; the minimum.
#   Rscript dev/rel089-flatfix/review/xlib.R <lib> <case-id> <out-dir>
a <- commandArgs(TRUE)
lib <- a[1]; id <- a[2]; out <- a[3]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
.libPaths(c(lib, "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(frmtmb))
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
invisible(fc_capture(cs$fit(d)))
t <- vapply(1:5, function(i) sec(fc_capture(cs$fit(d))), 0)
row <- data.frame(id = id, lib = basename(lib),
                  ver = as.character(packageVersion("frmtmb")),
                  frm = min(t), row.names = NULL)
fc_write_tsv(row, file.path(out, paste0(id, "--", basename(lib), ".tsv")))
cat("XLIB DONE", id, basename(lib), min(t), "\n")
