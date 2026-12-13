# Lane cert: frm() time of one corpus case on one build.
#   Rscript dev/cert-timing.R <libs separated by ;> <case-id> <out.tsv>
# Run from the worktree root. Draw 0. One discarded warm-up frm(), then 3
# rounds of two frm() calls (slots a and b); each slot reports its
# minimum over the rounds. frm_a / frm_b is the timing control and must
# read near 1. dev/cert-timing.sh runs the two builds one after the other
# for each case, in alternating order, so drift between them cancels.
# Sys.time(), since proc.time() ticks at 10 ms here (as dsynth-timing.R).
a <- commandArgs(TRUE)
source("dev/cert-corpus/lib.R")
fc_setup(a[1])
id <- a[2]
cs <- fc_load_cases(id)[[1]]
for (p in cs$packages) suppressPackageStartupMessages(
  library(p, character.only = TRUE))
d <- fc_draw_data(cs, 0)
sec <- function(expr) {
  t0 <- as.numeric(Sys.time()); force(expr); as.numeric(Sys.time()) - t0
}
invisible(fc_capture(cs$fit(d)))
ta <- tb <- numeric(3)
for (r in 1:3) {
  ta[r] <- sec(fc_capture(cs$fit(d)))
  tb[r] <- sec(fc_capture(cs$fit(d)))
}
row <- data.frame(id = id, lib = a[1],
                  frmtmb = as.character(utils::packageVersion("frmtmb")),
                  frm_a = min(ta), frm_b = min(tb))
utils::write.table(row, a[3], sep = "\t", quote = FALSE, row.names = FALSE,
                   append = file.exists(a[3]),
                   col.names = !file.exists(a[3]))
cat("TIMING", id, min(ta), min(tb), "\n")
