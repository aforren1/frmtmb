# Lane certlow, driver 6: which audited files changed a returned level
# between two audit runs (dev/certlow-audit-run.R TSVs). Per file, the
# sorted (test, where, level, reasons) of its events; a file whose list
# differs prints "CHANGED <pkg> <file>", with the events only one run has.
#   Rscript dev/certlow-audit-cmp.R <old dir> <new dir>
a <- commandArgs(TRUE)
rd <- function(f) {
  if (!file.exists(f) || !file.size(f)) return(character(0))
  sp <- strsplit(readLines(f, warn = FALSE), "\t", fixed = TRUE)
  sp <- lapply(sp, function(r) {
    if (length(r) == 10L) c(r[1:8], NA, r[9:10]) else r
  })
  x <- as.data.frame(do.call(rbind, sp), stringsAsFactors = FALSE)
  names(x) <- c("test", "par", "class", "est", "code", "at_max", "grad",
                "where", "level", "reasons", "event")
  x <- x[!duplicated(x$event), ]
  sort(paste(x$test, x$where, x$level, x$reasons, sep = " | "))
}
fs <- union(list.files(a[1], "[.]tsv$"), list.files(a[2], "[.]tsv$"))
n <- 0L
for (f in sort(fs)) {
  o <- rd(file.path(a[1], f))
  w <- rd(file.path(a[2], f))
  if (identical(o, w)) next
  n <- n + 1L
  pf <- sub("[.]tsv$", "", f)
  cat("CHANGED", sub("--.*", "", pf), sub(".*--", "", pf), "\n")
  to <- table(o)
  tw <- table(w)
  k <- union(names(to), names(tw))
  for (e in k) {
    no <- if (e %in% names(to)) to[[e]] else 0L
    nw <- if (e %in% names(tw)) tw[[e]] else 0L
    if (no != nw) cat(sprintf("   old %2d new %2d  %s\n", no, nw, substr(e, 1, 150)))
  }
}
cat("CMP DONE", n, "files changed\n")
