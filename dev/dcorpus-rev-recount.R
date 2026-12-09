# Reviewer (d089 dcorpus): is the summary reproducible from results.tsv?
#   Rscript dev/dcorpus-rev-recount.R <run-dir> <copy-dir>
# 1. Re-classifies every row of <run-dir>/results.tsv from its own columns
#    with fc_classify() and counts rows whose outcome differs.
# 2. Recounts outcomes by kind (draws, and cases by majority) with plain
#    table() calls, independent of summarize.R.
# 3. Copies results.tsv to <copy-dir>, runs summarize.R's code there (by
#    source with commandArgs replaced), and reports whether summary.md is
#    byte-identical to the run's.
# 4. Lists draws flagged ref_beaten, rows with se_huge (an SE turned
#    infinite by se_inf at the fit), and controls not CORRECT-QUIET.
a <- commandArgs(TRUE)
run <- a[1]; cp <- a[2]
source("dev/fitcorpus/lib.R")
r <- fc_read_tsv(file.path(run, "results.tsv"))
cat("rows", nrow(r), "cases", length(unique(r$id)), "\n")
lg <- function(x) x %in% c(TRUE, "TRUE")
re <- vapply(seq_len(nrow(r)), function(i) {
  x <- as.list(r[i, ])
  x$warned <- lg(x$warned); x$no_max <- lg(x$no_max)
  x$value_settled <- lg(x$value_settled); x$se_settled <- lg(x$se_settled)
  x$se_scored <- if (is.na(x$se_scored)) NA else lg(x$se_scored)
  for (k in c("se_lost_wrong", "se_finite_wrong")) if (is.na(x[[k]])) x[[k]] <- ""
  fc_classify(x)
}, "")
bad <- which(re != r$outcome)
cat("re-classified rows differing from outcome:", length(bad), "\n")
if (length(bad)) print(head(data.frame(id = r$id[bad], k = r$k[bad],
                                        stored = r$outcome[bad], re = re[bad]), 20))
cat("\n-- draws by kind --\n")
print(table(r$kind, r$outcome))
maj <- tapply(r$outcome, r$id, function(o) names(which.max(table(o))))
kind <- tapply(r$kind, r$id, `[`, 1)
cat("\n-- cases by kind (majority) --\n")
print(table(kind, maj[names(kind)]))
uns <- tapply(r$outcome, r$id, function(o) length(unique(o)) > 1)
cat("\ncases with more than one outcome:", sum(uns), "\n")
print(tapply(r$outcome, r$id, function(o) paste(names(table(o)), table(o),
                                               sep = "=", collapse = " "))[uns])
cat("\n-- ref_beaten draws --\n")
rb <- r[lg(r$ref_beaten), c("id", "k", "gap")]
print(rb)
cat("\n-- se_huge rows (fit SE turned Inf by se_inf) --\n")
if (!is.null(r$se_huge)) { h <- r[!is.na(r$se_huge) & nzchar(r$se_huge), c("id", "k", "outcome", "se_huge")]
print(table(h$id, h$outcome)) }
cat("\n-- controls not CORRECT-QUIET (draws) --\n")
cc <- r[r$kind == "CONTROL" & r$outcome != "CORRECT-QUIET", ]
print(table(cc$id, cc$outcome))
# 3. summarize.R on a copy
dir.create(cp, showWarnings = FALSE, recursive = TRUE)
file.copy(file.path(run, "results.tsv"), file.path(cp, "results.tsv"),
          overwrite = TRUE)
commandArgs <- function(trailingOnly = FALSE) cp
sink(tempfile())
source("dev/fitcorpus/summarize.R")
sink()
s1 <- readLines(file.path(run, "summary.md"))
s2 <- readLines(file.path(cp, "summary.md"))
s2 <- gsub(cp, run, s2, fixed = TRUE)
cat("\nsummary.md identical after the path is swapped:", identical(s1, s2),
    "; lines", length(s1), length(s2), "\n")
if (!identical(s1, s2)) {
  d <- which(s1[seq_len(min(length(s1), length(s2)))] !=
               s2[seq_len(min(length(s1), length(s2)))])
  print(head(cbind(s1[d], s2[d]), 10))
}
cat("RECOUNT DONE\n")
