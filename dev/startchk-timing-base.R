# Lane startchk: the fit time of a library with the start check off, for
# the cost base. Run once on rellib-r31 and once on the lane's build (its
# check turned off through the namespace's cert_starts_default), each in
# its own process, two rounds alternated by the driver. Per case: a
# discarded warm-up fit of draw 0, then the minimum of three fits.
#   bash dev/fitcorpus/rscript.sh dev/startchk-timing-base.R <lib> <out.tsv> <ids-file> <tag>
a <- commandArgs(TRUE)
lib <- a[1]
out <- a[2]
ids <- readLines(a[3])
tag <- a[4]
source("dev/startchk-corpus/lib.R")
fc_setup(lib)
ns <- asNamespace("frmtmb")
if (exists("cert_starts_default", ns)) {
  unlockBinding("cert_starts_default", ns)
  assign("cert_starts_default", 0L, envir = ns)
  lockBinding("cert_starts_default", ns)
  cat("check off: cert_starts_default 0\n")
}
rows <- list()
for (id in ids) {
  cs <- fc_load_cases(id)[[1]]
  for (p in cs$packages) suppressPackageStartupMessages(
    library(p, character.only = TRUE))
  d <- fc_draw_data(cs, 0)
  invisible(fc_capture(cs$fit(d)))
  s <- vapply(1:3, function(i) {
    t0 <- as.numeric(Sys.time())
    invisible(fc_capture(cs$fit(d)))
    as.numeric(Sys.time()) - t0
  }, 0)
  rows[[id]] <- data.frame(id = id, kind = cs$kind, tag = tag, sec = min(s))
  cat(sprintf("%s %s %.4f\n", tag, id, min(s)))
}
fc_write_tsv(do.call(rbind, rows), out)
cat("STARTCHK TIMING BASE DONE", tag, length(ids), "\n")
