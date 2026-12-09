# Compares the outcomes of two runs case by case (cases in both): whether
# each draw has the same outcome, and whether each case's set of outcome
# classes is the same. Prints one line per differing case and a summary.
#   Rscript dev/fitcorpus/compare-runs.R <out-a> <out-b>
# Run from the worktree root.
a <- commandArgs(TRUE)
source("dev/fitcorpus/lib.R")
ra <- fc_read_tsv(file.path(a[1], "results.tsv"))
rb <- fc_read_tsv(file.path(a[2], "results.tsv"))
ids <- intersect(unique(ra$id), unique(rb$id))
same_draw <- 0L
same_set <- 0L
for (i in ids) {
  x <- ra[ra$id == i, c("k", "outcome")]
  y <- rb[rb$id == i, c("k", "outcome")]
  m <- merge(x, y, by = "k")
  sd <- nrow(m) == nrow(x) && all(m$outcome.x == m$outcome.y)
  ss <- identical(sort(unique(x$outcome)), sort(unique(y$outcome)))
  same_draw <- same_draw + sd
  same_set <- same_set + ss
  if (!sd) {
    cat(sprintf("%-32s %s | %s\n", i,
                paste(names(table(x$outcome)), table(x$outcome), sep = "=",
                      collapse = " "),
                paste(names(table(y$outcome)), table(y$outcome), sep = "=",
                      collapse = " ")))
  }
}
cls <- function(r) sort(unique(r$outcome[r$id %in% ids]))
cat(sprintf(paste0("COMPARE %s vs %s: %d cases; same outcome on every ",
                   "draw %d; same outcome classes %d; classes %s | %s\n"),
            a[1], a[2], length(ids), same_draw, same_set,
            paste(cls(ra), collapse = ","), paste(cls(rb), collapse = ",")))
