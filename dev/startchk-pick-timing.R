# Lane startchk: the ids the timing run times: every CONTROL case, and
# every DEFECT and NOREPRO case whose draw 0 the lane's build fitted as
# tier T3 (the gate), from <join-dir>/results.tsv.
#   Rscript dev/startchk-pick-timing.R <join-dir> > <ids-file>
x <- utils::read.delim(file.path(commandArgs(TRUE)[1], "results.tsv"),
                       stringsAsFactors = FALSE)
x <- x[as.integer(x$k) == 0L, ]
ids <- sort(unique(x$id[x$kind == "CONTROL" |
                          (x$cert_tier %in% "T3")]))
writeLines(ids)
