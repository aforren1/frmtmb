# Lane quadanchor, fix round 3: the shortfall from the half-normal limit
# per fit, on a subset of roundings, for several sweep tags side by side
# (logs dev/quadanchor-log/sw-<tag>-<ver>-<case>.txt).
#   Rscript dev/quadanchor-short-sub.R <ver> <ks> <tag...>
a <- commandArgs(TRUE)
ver <- a[1]
ks <- eval(parse(text = a[2]))
tags <- a[-(1:2)]
sup <- c(symsmall = -85.13571698, weak = -74.54871708)
fld <- function(l, key) {
  vapply(strsplit(l, " +"), function(v) v[which(v == key)[1] + 1], "")
}
for (cs in names(sup)) {
  cat(sprintf("%s, %s, k in %s\n", cs, ver, a[2]))
  cat(sprintf("  %-8s %s\n", "tag", paste(sprintf("%8s", paste0("k", ks)),
                                          collapse = "")))
  for (tag in tags) {
    x <- grep("^FIT ", readLines(sprintf("dev/quadanchor-log/sw-%s-%s-%s.txt",
                                         tag, ver, cs)), value = TRUE)
    k <- as.integer(fld(x, "k"))
    x <- x[k %in% ks]
    k <- k[k %in% ks]
    sh <- sup[[cs]] - as.numeric(fld(x, "exact"))
    nw <- as.integer(fld(x, "nwarn"))
    tm <- as.numeric(fld(x, "time"))
    cat(sprintf("  %-8s %s | median %.4f max %.4f silent %d time median %.1f max %.1f\n",
                tag, paste(sprintf("%8.4f", sh[order(k)]), collapse = ""),
                stats::median(sh), max(sh), sum(nw == 0 & sh > 1e-3),
                stats::median(tm), max(tm)))
  }
}
