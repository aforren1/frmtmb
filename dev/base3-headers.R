# Counts the log headers and the end lines of lane base3's corpus runs: for
# each run, the case logs, each header line (package, version, path), the
# logs with exactly one header, and the logs that end in "RUN DONE".
#   Rscript dev/base3-headers.R
# Run from the worktree root. Reads dev/base3-out/{r31,r88on31}/logs/*.log.
for (run in c("r31", "r88on31")) {
  f <- list.files(file.path("dev/base3-out", run, "logs"), "[.]log$", full.names = TRUE)
  f <- f[basename(f) != "bind.log"]
  cat(sprintf("== %s: %d case logs\n", run, length(f)))
  hdr <- character(0); one <- 0L; done <- 0L
  for (x in f) {
    l <- readLines(x, warn = FALSE)
    h <- grep("^(frmtmb|RTMB|TMB|brms|libPaths) ", l, value = TRUE)
    hdr <- c(hdr, h)
    one <- one + (sum(grepl("^frmtmb ", l)) == 1L)
    done <- done + any(grepl("^RUN DONE", l))
  }
  t <- table(trimws(hdr))
  for (i in names(t)) cat(sprintf("%4d  %s\n", t[[i]], i))
  cat(sprintf("logs with exactly one frmtmb header: %d of %d\n", one, length(f)))
  cat(sprintf("logs with a RUN DONE line: %d of %d\n", done, length(f)))
}
cat("HEADERS DONE\n")
