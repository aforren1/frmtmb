# rel085 key-table copy (lane quadanchor) of dev/quadanchor-table.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - sweep log path: dev/quadanchor-log/sw-<tag>-<ver>-<case>.txt -> dev/rel085-log/kt/quadanchor-sw-<tag>-<ver>-<case>.txt (the queue's item logs)
# ----- original script follows -----
# Lane quadanchor: item 5259's table from the sweep logs, per BLAS build
# and case: fits more than 1e-3 off the exact value at their estimate
# ("wrong") and how many of those carry no warning; fits more than 1e-3
# short of the supremum of the exact log-likelihood ("short"), how many
# of those carry no warning, and the largest shortfall. The suprema are
# the half-normal limits of the review of lane quadanchor's profile
# (dev/reviews/quadanchor-review-log/profile-{sym,weak}.txt; other
# parameters re-optimized): SYMSMALL -85.13571698, WEAK -74.54871708.
# ALPHAX has two alpha coefficients and no profile: its columns read NA.
#   Rscript dev/quadanchor-table.R <tag> [<tag>...]
tags <- commandArgs(TRUE)
sup <- c(alphax = NA, symsmall = -85.13571698, weak = -74.54871708)
fld <- function(l, key) {
  vapply(strsplit(l, " +"), function(v) v[which(v == key)[1] + 1], "")
}
cat(sprintf("%-8s %-7s %-9s %13s %15s %11s %s\n", "tag", "BLAS", "case",
            "wrong/silent", "short/silent", "max short", "max |diff|"))
for (tag in tags) for (ver in c("ref", "0.3.32", "0.3.26")) {
  for (cs in names(sup)) {
    f <- sprintf("dev/rel085-log/kt/quadanchor-sw-%s-%s-%s.txt", tag, ver, cs)
    if (!file.exists(f)) next
    x <- grep("^FIT ", readLines(f), value = TRUE)
    d <- as.numeric(fld(x, "diff"))
    ex <- as.numeric(fld(x, "exact"))
    nw <- as.integer(fld(x, "nwarn"))
    sh <- sup[[cs]] - ex
    w <- abs(d) > 1e-3
    s <- sh > 1e-3
    cat(sprintf("%-8s %-7s %-9s %8d / %2d %10s %11s %s\n", tag, ver, cs,
                sum(w), sum(w & nw == 0),
                if (is.na(sup[[cs]])) "NA" else
                  sprintf("%d / %2d", sum(s), sum(s & nw == 0)),
                if (is.na(sup[[cs]])) "NA" else sprintf("%.4f", max(sh)),
                sprintf("%.4f", max(abs(d)))))
  }
}
