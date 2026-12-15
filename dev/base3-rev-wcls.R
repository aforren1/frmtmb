# Reviewer of lane base3: warning classes of 0.89.1 on rellib-r31 that
# baseline-088 never raised, by kind and outcome; and the classes on the
# draws that moved from silent to warned.
#   Rscript dev/base3-rev-wcls.R
# Run from the worktree root. No fit.
rd <- function(p) utils::read.delim(p, sep = "\t", quote = "", colClasses = "character",
                                    na.strings = character(0), comment.char = "")
b <- rd("dev/fitcorpus/data/baseline-088.tsv")
n <- rd("dev/fitcorpus/data/baseline-089.tsv")
sp <- function(x) unlist(strsplit(x[x != "NA" & nzchar(x)], ";", fixed = TRUE))
cb <- unique(sp(b$wcls)); cn <- unique(sp(n$wcls))
cat("classes in b", length(cb), "in n", length(cn), "\n")
new <- setdiff(cn, cb)
cat("new in n:", paste(new, collapse = " "), "\n")
cat("gone in n:", paste(setdiff(cb, cn), collapse = " "), "\n")
for (cl in new) {
  has <- vapply(strsplit(n$wcls, ";", fixed = TRUE), function(z) cl %in% z, NA)
  t <- table(paste(n$kind[has], n$outcome[has]))
  cat(sprintf("  %s: %d draws; %s\n", cl, sum(has), paste(names(t), t, sep = "=", collapse = " ")))
  only <- has & !grepl(";", n$wcls)
  cat(sprintf("    sole class on %d draws: %s\n", sum(only), paste(unique(n$id[only]), collapse = " ")))
}
m <- match(paste(b$id, b$k), paste(n$id, n$k))
mv <- b$warned != "TRUE" & n$warned[m] == "TRUE"
cat("\ndraws silent/quiet in b and warned in n:", sum(mv), "\n")
t <- table(paste(n$id[m][mv], n$wcls[m][mv]))
for (i in names(t)) cat(" ", t[[i]], i, "\n")
mq <- b$warned == "TRUE" & n$warned[m] != "TRUE"
cat("draws warned in b and not in n:", sum(mq), "\n")
t <- table(paste(b$id[mq], b$wcls[mq], "->", n$outcome[m][mq]))
for (i in names(t)) cat(" ", t[[i]], i, "\n")
cat("WCLS DONE\n")
