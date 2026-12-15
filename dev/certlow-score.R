# Lane certlow: the [JOIN] sample (DEFECT draws 0..4, CONTROL draw 0) on
# the lane build against rellib-r31 (frmtmb 0.89.1), draw by draw, and
# the sar() control of lane r2cases on its 20 draws, both arms.
#   Rscript dev/certlow-score.R <before-dir> <after-dir> <sar-before> <sar-after>
# Run from the worktree root.
source("dev/certlow-corpus/lib.R")
a <- commandArgs(TRUE)
rd <- function(d) fc_read_tsv(file.path(d, "results.tsv"))
base <- rd(a[1]); new <- rd(a[2])
key <- function(x) paste(x$id, x$k)
smp <- function(x) (x$kind == "DEFECT" & as.integer(x$k) <= 4L) |
  (x$kind == "CONTROL" & as.integer(x$k) == 0L)
base <- base[smp(base) & base$id != "c-ext-spat-sar-complete", ]
cat("sample rows, before arm:", nrow(base), " DEFECT",
    sum(base$kind == "DEFECT"), " CONTROL", sum(base$kind == "CONTROL"), "\n")
m <- match(key(base), key(new))
cat("before-arm draws missing from the after arm:", sum(is.na(m)), "\n")
b <- base$outcome; n <- new$outcome[m]
lev <- sort(unique(c(b, n)))
for (kd in c("DEFECT", "CONTROL")) {
  cat("\n== outcome classes,", kd, "\n")
  print(rbind(before = table(factor(b[base$kind == kd], levels = lev)),
              after = table(factor(n[base$kind == kd], levels = lev))))
}
tr <- function(x) as.character(x) %in% "TRUE"
cat("\ncontrols warned: before", sum(base$kind == "CONTROL" & tr(base$warned)),
    " after", sum(base$kind == "CONTROL" & tr(new$warned[m])),
    "of", sum(base$kind == "CONTROL"), "\n")
nz <- function(x) ifelse(is.na(x), "", as.character(x))
ch <- (b != n) %in% TRUE | nz(base$wcls) != nz(new$wcls[m])
ch[is.na(ch)] <- TRUE
cat("\n== changed draws (outcome or warning classes)\n")
if (any(ch)) {
  print(data.frame(id = base$id[ch], k = base$k[ch], before = b[ch],
                   after = n[ch], wcls_before = base$wcls[ch],
                   wcls_after = new$wcls[m][ch]), right = FALSE)
}
rank_right <- function(o) grepl("^CORRECT", o)
silent <- function(o) grepl("SILENT$", o)
worse <- (b != n) %in% TRUE & ((rank_right(b) & !rank_right(n)) |
  (b == "CORRECT-QUIET" & n == "CORRECT-WARNED") |
  (!rank_right(b) & !silent(b) & silent(n)) |
  (grepl("^SE-WRONG", b) & grepl("^SHORT", n)))
cat("\ndraws worse after than before:", sum(worse), "\n")
r <- base$id == "d-nl-ridge-weakprior"
cat("\nd-nl-ridge-weakprior: before", paste(b[r], collapse = ","), "\n",
    "                     after ", paste(n[r], collapse = ","), "\n")
cat("  warning classes after:", paste(new$wcls[m][r], collapse = " | "), "\n")
for (i in 3:4) {
  s <- rd(a[i])
  cat("\n== c-ext-spat-sar-complete,", c("", "", "before", "after")[i], "arm,",
      nrow(s), "draws\n")
  print(table(s$outcome))
  cat("warned:", sum(tr(s$warned)), " warning classes:",
      paste(unique(nz(s$wcls)[nzchar(nz(s$wcls))]), collapse = " | "), "\n")
}
cat("SCORE DONE\n")
