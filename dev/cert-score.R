# Lane cert: the [JOIN] sample on the lane build against the baseline.
#   Rscript dev/cert-score.R <out-dir>
# Run from the worktree root. <out-dir>/results.tsv is run.R's output on
# the lane build (DEFECT draws 0..4, CONTROL draw 0, NOREPRO not run);
# the 0.88.0 arm is data/baseline-088.tsv (rellib-r29), the same draws.
source("dev/cert-corpus/lib.R")
out <- commandArgs(TRUE)[1]
new <- fc_read_tsv(file.path(out, "results.tsv"))
base <- fc_read_tsv("dev/cert-corpus/data/baseline-088.tsv")
key <- function(x) paste(x$id, x$k)
smp <- (base$kind == "DEFECT" & as.integer(base$k) <= 4L) |
  (base$kind == "CONTROL" & as.integer(base$k) == 0L)
base <- base[smp, ]
cat("sample rows in baseline:", nrow(base), " DEFECT",
    sum(base$kind == "DEFECT"), " CONTROL", sum(base$kind == "CONTROL"), "\n")
cat("rows in the lane run:", nrow(new), "\n")
m <- match(key(base), key(new))
cat("baseline draws missing from the lane run:", sum(is.na(m)), "\n")
b <- base$outcome
n <- new$outcome[m]
cat("\n== outcome classes, DEFECT draws 0..4\n")
print(rbind(`0.88.0` = table(factor(b[base$kind == "DEFECT"], levels = sort(unique(c(b, n))))),
            lane = table(factor(n[base$kind == "DEFECT"], levels = sort(unique(c(b, n)))))))
cat("\n== outcome classes, CONTROL draw 0\n")
print(rbind(`0.88.0` = table(factor(b[base$kind == "CONTROL"], levels = sort(unique(c(b, n))))),
            lane = table(factor(n[base$kind == "CONTROL"], levels = sort(unique(c(b, n)))))))
tr <- function(x) as.character(x) %in% "TRUE"
cat("\ncontrols warned: 0.88.0", sum(base$kind == "CONTROL" & tr(base$warned)),
    " lane", sum(base$kind == "CONTROL" & tr(new$warned[m])),
    "of", sum(base$kind == "CONTROL"), "\n")
cat("\n== transitions (0.88.0 -> lane), changed draws only\n")
ch <- (b != n) %in% TRUE
print(table(paste(b[ch], "->", n[ch])))
if (any(ch)) {
  cat("\nchanged draws:\n")
  print(data.frame(id = base$id[ch], k = base$k[ch], base = b[ch], lane = n[ch],
                   wcls_base = base$wcls[ch], wcls_lane = new$wcls[m][ch]),
        right = FALSE)
}
# worse: a right draw that is now wrong or warned, a warned wrong draw
# now silent, or a wrong draw that is wrong in a worse way (short)
rank_right <- function(o) grepl("^CORRECT", o)
silent <- function(o) grepl("SILENT$", o)
worse <- ch & ((rank_right(b) & !rank_right(n)) |
                 (b == "CORRECT-QUIET" & n == "CORRECT-WARNED") |
                 (!rank_right(b) & !silent(b) & silent(n)) |
                 (grepl("^SE-WRONG", b) & grepl("^SHORT", n)))
cat("\ndraws worse than 0.88.0:", sum(worse), "\n")
cat("\n== warning classes on the lane build, DEFECT draws\n")
print(sort(table(unlist(strsplit(new$wcls[m][base$kind == "DEFECT" &
                                               !is.na(new$wcls[m])], ";"))),
           decreasing = TRUE))
cat("\n== message classes on the lane build, all sample draws\n")
print(sort(table(unlist(strsplit(new$mcls[m][!is.na(new$mcls[m])], ";"))),
           decreasing = TRUE))
cat("score done\n")
