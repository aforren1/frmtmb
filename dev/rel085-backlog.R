# The 0.85.0 section of dev/test-backlog.md after the --union merge of
# dev/rel085-merge.sh: the lanes' "Filed in the round of 2026-11-22"
# heading renamed to the release's, a blank line before each lane's
# subsection (the union merge dropped it), the two MEDIUM items on
# test-curve-gratia.R (parity3, smoothsd) closed against lane gratia's
# fix, and the consolidation's filings. Item text is not edited.
# Rerunnable: each step reads "already" once done.
#
#   Rscript dev/rel085-backlog.R
f <- "C:/Users/adf44/source/r/frmtmb-wt-rel085/dev/test-backlog.md"
x <- sub("\r$", "", readLines(f, warn = FALSE))
new_h <- "## Filed at the 0.85.0 release (2026-11-30)"
old_h <- "## Filed in the round of 2026-11-22"
if (any(x == old_h)) {
  stopifnot(sum(x == old_h) == 1L, !any(x == new_h))
  x[x == old_h] <- new_h
  cat("heading renamed\n")
} else cat("heading: already\n")
s <- which(x == new_h)
e <- which(x == "## Filed at the 0.84.0 release (2026-11-16)")
stopifnot(length(s) == 1L, length(e) == 1L, s < e)
# a blank line before each subsection
h <- which(grepl("^### ", x) & seq_along(x) > s & seq_along(x) < e)
add <- h[nzchar(x[h - 1L])]
for (i in rev(add)) x <- append(x, "", after = i - 1L)
cat("blank lines added before subsections:", length(add), "\n")
e <- which(x == "## Filed at the 0.84.0 release (2026-11-16)")
# close the two gratia items: after the item's last line
closed <- paste0(
  "  CLOSED in the round of 2026-11-22 (lane gratia): gratia 0.12.1 ",
  "changed `confint(type = \"simultaneous\")` by design (the whole ",
  "predictor at the column means, divided by its own SE); ",
  "test-curve-gratia.R compares against that construction, frm_curve() ",
  "unchanged, Suggests gratia (>= 0.12.1) (dev/gratia-findings.md).")
it <- which(grepl("^- \\*\\*MEDIUM\\. test-curve-gratia\\.R fails against",
                  x) & seq_along(x) > s & seq_along(x) < e)
stopifnot(length(it) == 2L)
for (i in rev(it)) {
  j <- i + 1L
  while (j < e && grepl("^  ", x[j]) && !grepl("^  CLOSED", x[j])) {
    j <- j + 1L
  }
  if (grepl("^  CLOSED in the round of 2026-11-22 \\(lane gratia\\)", x[j])) {
    cat("gratia item at", i, ": already\n")
    next
  }
  x <- append(x, closed, after = j - 1L)
  cat("gratia item at", i, "closed\n")
}
e <- which(x == "## Filed at the 0.84.0 release (2026-11-16)")
cons <- c(
  "### From the consolidation",
  "",
  "Record: `dev/round-20261122.md`.",
  "",
  "- **LOW. A retry start of the smooth-sd refit clamped to the stop reads",
  "  as a tie and sends the run up** (smoothsd short check 3,",
  "  `dev/reviews/2026-11-30-smoothsd-short3.md`). Fix as the check says:",
  "  skip a retry whose start equals the stop, and where `log(sc) - off` is",
  "  not below the stop, retry below the stop instead (`p[j] - off`).",
  "- **LOW. `nl_rows_beside()`'s `d > 0` also holds the common shift that",
  "  a fall of sigma gives every row** under a family with a scale",
  "  parameter (nlpole short check 5,",
  "  `dev/reviews/2026-11-30-nlpole-short5.md`). If it matters, compare",
  "  against the median row's `d`, with no new threshold.",
  "- **LOW. `tape_at()` tapes the quadrature rule again for a parameter",
  "  template it has taped before**: 12 of 32 tapes repeat, about a quarter",
  "  of a run-off fit (6.4 of 26.9 s; quadanchor short check 3,",
  "  `dev/reviews/2026-11-30-quadanchor-short3.md`). Caching the tape",
  "  object by template, as `score()` caches its values, needs an identity",
  "  check on the sweep first: the callers share the object's state.",
  "- **MEDIUM. Fits at the maximum on a slope far from zero still warn**",
  "  (11 of 1200 grid fits, 13 of 220 out of sample, after route (b)): the",
  "  user's open item since 2026-11-24, no objection. Lane slopecenter",
  "  filed it above, under \"From lane slopecenter\", with its numbers;",
  "  the pre-fit is unsound on 11 of the 13 out-of-sample fits, and the",
  "  other 2 are on designs the default does not engage.",
  "")
if (any(x == "### From the consolidation" & seq_along(x) > s &
          seq_along(x) < e)) {
  cat("consolidation filings: already\n")
} else {
  x <- append(x, cons, after = e - 1L)
  cat("consolidation filings added\n")
}
con <- file(f, open = "wb")
writeLines(x, con, sep = "\r\n")
close(con)
s <- which(x == new_h)
e <- which(x == "## Filed at the 0.84.0 release (2026-11-16)")
sec <- x[s:(e - 1L)]
cat("section: lines", length(sec), "| HIGH", sum(grepl("^- \\*\\*HIGH", sec)),
    "MEDIUM", sum(grepl("^- \\*\\*MEDIUM", sec)),
    "LOW", sum(grepl("^- \\*\\*LOW", sec)),
    "| CLOSED lines", sum(grepl("^  CLOSED", sec)), "\n")
cat("subsections:", paste(sub("^### ", "", grep("^### ", sec, value = TRUE)),
                          collapse = "; "), "\n")
cat("CLOSED lines of the round in the whole file:",
    sum(grepl("^  CLOSED in the round of 2026-11-22", x)), "\n")
cat("BACKLOG DONE\n")
