# Lane sedrop (round R1): the [JOIN] sample (DEFECT draws 0 to 4, every
# CONTROL at draw 0) on the lane's build against the 0.88.0 baseline,
# draw by draw, scored by the corpus's own rules (run.R's outcome).
#   Rscript dev/sedrop-join-compare.R <run dir> [<run dir> ...]
# Run from the worktree root. Prints the outcome-class counts both ways,
# every draw whose outcome changed, the draws worse than 0.88.0's, and
# the controls warned.
a <- commandArgs(TRUE)
source("dev/sedrop-corpus/lib.R")
base <- fc_read_tsv("dev/sedrop-corpus/data/baseline-088.tsv")
base <- base[(base$kind == "DEFECT" & as.integer(base$k) <= 4L) |
               (base$kind == "CONTROL" & as.integer(base$k) == 0L), ]
new <- do.call(rbind, lapply(a, function(d) {
  x <- fc_read_tsv(file.path(d, "results.tsv"))
  x[] <- lapply(x, as.character)
  x
}))
new <- new[(new$kind == "DEFECT" & as.integer(new$k) <= 4L) |
             (new$kind == "CONTROL" & as.integer(new$k) == 0L), ]
key <- function(x) paste(x$id, x$k)
m <- merge(base[, c("id", "kind", "k", "outcome", "warned", "wcls")],
           new[, c("id", "kind", "k", "outcome", "warned", "wcls",
                   "frmtmb")],
           by = c("id", "kind", "k"), suffixes = c(".088", ".lane"),
           all = TRUE)
cat("frmtmb versions in the lane rows:",
    paste(unique(new$frmtmb), collapse = ","), "\n")
for (kd in c("DEFECT", "CONTROL")) {
  x <- m[m$kind == kd, ]
  cat("\n==", kd, nrow(x), "draws (0.88.0 rows",
      sum(!is.na(x$outcome.088)), ", lane rows",
      sum(!is.na(x$outcome.lane)), ")\n")
  cls <- sort(unique(c(x$outcome.088, x$outcome.lane)))
  cls <- cls[!is.na(cls)]
  tab <- data.frame(outcome = cls,
                    `0.88.0` = vapply(cls, function(c) sum(x$outcome.088 %in% c), 0L),
                    lane = vapply(cls, function(c) sum(x$outcome.lane %in% c), 0L),
                    check.names = FALSE)
  print(tab, row.names = FALSE)
}
# worse: a lower rank (warned-wrong and refusals tie; silent is lowest);
# ERROR, UNSCORED and REF-BEATEN are listed whenever they change
rank <- c(`CORRECT-QUIET` = 4, `CORRECT-WARNED` = 3, `SE-WRONG-WARNED` = 2,
          `SHORT-WARNED` = 2, `CORRECT-REFUSED` = 2,
          `WRONG-REFUSED-RIGHTLY` = 2, `SE-WRONG-SILENT` = 0,
          `SHORT-SILENT` = 0)
ch <- m[is.na(m$outcome.088) | is.na(m$outcome.lane) |
          m$outcome.088 != m$outcome.lane, ]
cat("\n== changed draws:", nrow(ch), "\n")
if (nrow(ch)) {
  print(ch[, c("id", "k", "outcome.088", "outcome.lane", "wcls.088",
               "wcls.lane")], row.names = FALSE)
}
r0 <- rank[m$outcome.088]
r1 <- rank[m$outcome.lane]
worse <- (!is.na(r0) & !is.na(r1) & r1 < r0) |
  (xor(is.na(r0), is.na(r1)))
cat("\n== draws worse than 0.88.0's (or moving to or from an unranked",
    "outcome):", sum(worse), "\n")
if (any(worse)) print(m[worse, c("id", "k", "outcome.088", "outcome.lane")],
                      row.names = FALSE)
ctl <- m[m$kind == "CONTROL", ]
cat("\n== controls warned: 0.88.0", sum(ctl$warned.088 %in% "TRUE"), "of",
    nrow(ctl), "; lane", sum(ctl$warned.lane %in% "TRUE"), "of", nrow(ctl),
    "\n")
cat("JOIN COMPARE DONE\n")
