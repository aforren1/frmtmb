# Lane quadanchor: summarize the sweep logs of dev/quadanchor-sweep.sh.
#   Rscript dev/quadanchor-sweep-sum.R <tag>
# Per log: fits, fits run off (some |alpha coefficient| above 1e3), fits
# whose reported log-likelihood is more than 1e-3 off the exact one, how
# many of those carry no warning, the range of reported minus exact, and
# the warning classes.
tag <- commandArgs(TRUE)[1]
fs <- Sys.glob(sprintf("dev/quadanchor-log/sw-%s-*.txt", tag))
fld <- function(l, key) {
  vapply(strsplit(l, " +"), function(v) v[which(v == key)[1] + 1], "")
}
tot <- c(fits = 0, off = 0, wrong = 0, wrong_silent = 0, silent_off = 0)
for (f in fs) {
  x <- readLines(f)
  fit <- grep("^FIT ", x, value = TRUE)
  k <- as.integer(fld(fit, "k"))
  al <- lapply(sub(".* alpha +(.*) code .*", "\\1", fit), function(s) {
    as.numeric(strsplit(trimws(s), "[, ]+")[[1]])
  })
  off <- vapply(al, function(a) any(abs(a) > 1e3), NA)
  dif <- as.numeric(fld(fit, "diff"))
  nw <- as.integer(fld(fit, "nwarn"))
  cls <- fld(fit, "classes")
  wrong <- abs(dif) > 1e-3
  cat(sprintf(paste0("%-34s fits %2d runoff %2d wrong %2d wrong_silent %2d",
                     " runoff_silent %2d diff %+.4f..%+.4f exit %s\n"),
              basename(f), length(fit), sum(off), sum(wrong),
              sum(wrong & nw == 0), sum(off & nw == 0), min(dif), max(dif),
              sub("exit ", "", tail(grep("^exit", x, value = TRUE), 1))))
  cat("  wrong k:", paste(k[wrong], collapse = ","), "\n")
  cat("  wrong silent k:", paste(k[wrong & nw == 0], collapse = ","), "\n")
  tb <- table(unlist(strsplit(cls[cls != "none"], ",")))
  cat("  classes:", paste(names(tb), tb, sep = "=", collapse = " "), "\n")
  tot <- tot + c(length(fit), sum(off), sum(wrong), sum(wrong & nw == 0),
                 sum(off & nw == 0))
}
cat("TOTAL", paste(names(tot), tot, sep = "=", collapse = " "), "\n")
