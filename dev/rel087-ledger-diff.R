# The ported brms ledger before (0.86.0, brms 2.23.0) and after the
# regeneration against brms 2.24.0: outcome counts, the rows only in one
# ledger, and every shared row whose outcome, class or reason moved.
# The before ledger's ids are re-keyed to 2.24.0's lines
# (dev/rel087-linemap.py), so a row is matched by its assertion and not
# by a line number that moved; a row whose line changed in 2.24.0 shows
# as only in one.
#   Rscript dev/rel087-ledger-diff.R > dev/rel087-log/ledger-diff.txt
rd <- function(f) utils::read.delim(f, quote = "", colClasses = "character",
                                    na.strings = NULL)
a <- rd("dev/rel087-log/brmsport-ledger-before-remap.tsv")
b <- rd("dev/brmsport-ledger.tsv")
lv <- c("pass", "cannot transfer", "divergence", "defect")
cat("| outcome | 0.86.0 (2.23.0) | 0.87.0 (2.24.0) |\n|---|---|---|\n")
for (o in lv) cat("|", o, "|", sum(a$outcome == o), "|", sum(b$outcome == o),
                  "|\n")
cat("| **total** | **", nrow(a), "** | **", nrow(b), "** |\n\n", sep = "")
only_a <- setdiff(a$id, b$id)
only_b <- setdiff(b$id, a$id)
cat("Rows only before:", length(only_a), "| only after:", length(only_b),
    "\n")
for (k in only_a) cat("- before only:", k, "\n")
for (k in only_b) {
  cat("- after only:", k, b$outcome[b$id == k], "\n")
}
sh <- intersect(a$id, b$id)
a <- a[match(sh, a$id), ]
b <- b[match(sh, b$id), ]
mv <- which(a$outcome != b$outcome | a$class != b$class | a$reason != b$reason)
cat("\nShared rows whose outcome, class or reason moved:", length(mv), "\n\n")
for (i in mv) {
  cat(sprintf("- `%s`: %s / %s -> %s / %s\n", a$id[i], a$outcome[i],
              ifelse(nzchar(a$class[i]), a$class[i], "-"), b$outcome[i],
              ifelse(nzchar(b$class[i]), b$class[i], "-")))
}
