# Binds <out>/rows/*.tsv into <out>/results.tsv.
#   Rscript dev/fitcorpus/bind.R <out-dir>
out <- commandArgs(TRUE)[1]
source("dev/fitcorpus/lib.R")
fs <- list.files(file.path(out, "rows"), "[.]tsv$", full.names = TRUE)
all <- do.call(rbind, lapply(fs, function(f) {
  x <- fc_read_tsv(f)
  x[] <- lapply(x, as.character)
  x
}))
fc_write_tsv(all, file.path(out, "results.tsv"))
cat("bound", length(fs), "cases,", nrow(all), "rows\n")
