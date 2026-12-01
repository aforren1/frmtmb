# rel085 key-table copy (lane quadanchor) of dev/quadanchor-short.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - sweep log path: dev/quadanchor-log/sw-<tag>-<ver>-<case>.txt -> dev/rel085-log/kt/quadanchor-sw-<tag>-<ver>-<case>.txt (the queue's item logs)
# ----- original script follows -----
# Lane quadanchor, fix round 2: the short check's shortfall table (from
# the half-normal limit, 63 fits per case over three BLAS builds) for the
# given sweep tags, plus the fit times and the count of silent fits.
#   Rscript dev/quadanchor-short.R <tag> [<tag>...]
tags <- commandArgs(TRUE)
sup <- c(symsmall = -85.13571698, weak = -74.54871708)
fld <- function(l, key) {
  vapply(strsplit(l, " +"), function(v) v[which(v == key)[1] + 1], "")
}
cat(sprintf("%-6s %-9s %7s %7s %7s %10s %7s %9s\n", "tag", "case", "median",
            "q75", "max", ">0.03", "silent", "med time"))
for (tag in tags) for (cs in names(sup)) {
  x <- unlist(lapply(c("ref", "0.3.32", "0.3.26"), function(v) {
    grep("^FIT ", readLines(sprintf("dev/rel085-log/kt/quadanchor-sw-%s-%s-%s.txt",
                                    tag, v, cs)), value = TRUE)
  }))
  sh <- sup[[cs]] - as.numeric(fld(x, "exact"))
  nw <- as.integer(fld(x, "nwarn"))
  tm <- as.numeric(fld(x, "time"))
  cat(sprintf("%-6s %-9s %7.4f %7.4f %7.4f %4d of %2d %7d %9.1f\n", tag, cs,
              stats::median(sh), stats::quantile(sh, 0.75), max(sh),
              sum(sh > 0.03), length(sh), sum(nw == 0 & sh > 1e-3),
              stats::median(tm)))
}
