# Lane routeb: two lane runs of one TSV (dev/routeb-grid.R or
# dev/routeb-ms.R), row by row: every row whose values differ, ignoring
# the elapsed times and the arm label, with the columns that differ.
# Usage: Rscript dev/routeb-rowcmp.R <a.tsv> <b.tsv>
a <- commandArgs(TRUE)
rd <- function(f) utils::read.delim(f, stringsAsFactors = FALSE, quote = "",
                                    colClasses = "character")
x <- rd(a[1])
y <- rd(a[2])
stopifnot(identical(dim(x), dim(y)), identical(names(x), names(y)))
skip <- c("arm", grep("^el", names(x), value = TRUE))
cols <- setdiff(names(x), skip)
key <- if ("id" %in% names(x)) x$id else paste(x$design, x$seed)
n <- 0L
for (i in seq_len(nrow(x))) {
  d <- cols[x[i, cols] != y[i, cols] |
              is.na(x[i, cols]) != is.na(y[i, cols])]
  d <- d[!is.na(d)]
  if (length(d)) {
    n <- n + 1L
    cat(sprintf("  %s | differ: %s\n", key[i], paste(d, collapse = ",")))
  }
}
cat(sprintf("rows %d | differing %d\n", nrow(x), n))
