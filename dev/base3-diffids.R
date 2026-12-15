# Lists the cases with at least one draw whose outcome differs between two
# runs (draws matched by id and k), one id per line, and the count of
# differing draws. Draws in one run and not the other count as differing.
#   Rscript dev/base3-diffids.R <results-a.tsv> <results-b.tsv> <out-ids>
# Run from the worktree root.
a <- commandArgs(TRUE)
source("dev/base3-corpus/lib.R")
ra <- fc_read_tsv(a[1])
rb <- fc_read_tsv(a[2])
key <- function(x) paste(x$id, x$k)
m <- merge(data.frame(key = key(ra), id = ra$id, oa = ra$outcome),
           data.frame(key = key(rb), id = rb$id, ob = rb$outcome),
           by = c("key", "id"), all = TRUE)
dif <- is.na(m$oa) | is.na(m$ob) | m$oa != m$ob
ids <- sort(unique(m$id[dif]))
writeLines(ids, a[3])
cat(sprintf("DIFFIDS rows a %d, b %d; draws differing %d; cases %d: %s\n",
            nrow(ra), nrow(rb), sum(dif), length(ids),
            paste(ids, collapse = ",")))
