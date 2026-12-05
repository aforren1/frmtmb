# Bin 2 of the ported brms suite: the 0.86.0 ledger (brms 2.23.0, ids
# re-keyed to 2.24.0's lines by dev/rel087-linemap.py) against the
# regeneration against brms 2.24.0 (dev/brmsport-bin2-ledger.tsv):
# outcome counts, every row only in one ledger, every shared row whose
# outcome or class moved, and every value check that moved. Adapted from
# dev/rel086-bin2-diff.R, keyed by id alone because the line column of
# the before ledger is 2.23.0's.
#   Rscript dev/rel087-bin2-diff.R > dev/rel087-log/bin2-diff.txt
rd <- function(f) utils::read.delim(f, quote = "", colClasses = "character",
                                    na.strings = NULL)
b <- rd("dev/brmsport-bin2-ledger.tsv")
a <- rd("dev/rel087-log/brmsport-bin2-ledger-before-remap.tsv")
stopifnot(!anyDuplicated(a$id), !anyDuplicated(b$id))
cat("rows: 0.86.0", nrow(a), "| 0.87.0", nrow(b), "\n")
print(table(before = paste(a$outcome, a$class, sep = " / ")))
print(table(after = paste(b$outcome, b$class, sep = " / ")))
only_a <- setdiff(a$id, b$id); only_b <- setdiff(b$id, a$id)
cat("\nrows only in 0.86.0:", length(only_a), "| only in 0.87.0:",
    length(only_b), "\n")
for (k in only_a) cat("- 0.86.0 only:", k, "\n")
for (k in only_b) cat("- 0.87.0 only:", k, "\n")
sh <- intersect(a$id, b$id)
aa <- a[match(sh, a$id), ]; bb <- b[match(sh, b$id), ]
mv <- which(aa$outcome != bb$outcome | aa$class != bb$class)
cat("\nshared rows whose outcome or class moved:", length(mv), "\n")
writeLines(sprintf("- %s (%s, n %s): %s / %s -> %s / %s", aa$id[mv],
                   aa$target[mv], aa$n[mv], aa$outcome[mv], aa$class[mv],
                   bb$outcome[mv], bb$class[mv]))
m <- which(aa$value_check != bb$value_check |
             aa$value_verdict != bb$value_verdict |
             aa$value_class != bb$value_class)
cat("\nvalue checks whose outcome or verdict moved:", length(m), "\n")
for (i in m) {
  cat(sprintf("- %s: %s / %s / %s -> %s / %s / %s\n", aa$id[i],
              aa$value_check[i], aa$value_verdict[i], aa$value_class[i],
              bb$value_check[i], bb$value_verdict[i], bb$value_class[i]))
}
