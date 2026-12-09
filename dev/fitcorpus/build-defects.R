# Builds the DEFECT candidate list from its sources and joins it to the
# decisions in data/considered.tsv, so a reviewer can rebuild the list and
# see every candidate's fate. Writes data/defect-candidates.tsv.
#   Rscript dev/fitcorpus/build-defects.R
# Run from the worktree root.
#
# Sources (the brief's order):
#  T  the open silent-wrong and wrong-loud rows of the 0.87 triage
#     (round-briefs/triage-087/part-A.md, part-B.md, part-C.md);
#  S  every bold item of dev/test-backlog.md's section "Filed at the 0.88.0
#     release (2026-12-07)" (which holds the 0.88.0 MEDIUMs that
#     dev/round-20261205.md "Next round" names);
#  K  every other bold item of dev/test-backlog.md with no CLOSED line
#     whose text says a fit stops short, is silent, or has a wrong or lost
#     standard error (the regular expression `kw` below), found by the
#     review of lane dcorpus to hold items the first two miss.
# A T row is placed in today's backlog by its title at 259949fc. A considered
# row is placed at the block whose title shares the most leading words with
# its item text (at least three); a candidate matches the considered rows
# placed at its block.
source("dev/fitcorpus/lib.R")
bl <- readLines("dev/test-backlog.md", warn = FALSE)
norm <- function(s) {
  s <- tolower(gsub("[^A-Za-z0-9 ]+", " ", s))
  # a severity word before the title is not part of it
  s <- sub("^ *(high|medium|low|major) +", "", s)
  w <- strsplit(trimws(gsub(" +", " ", s)), " ")[[1]]
  paste(head(w, 6), collapse = " ")
}
cand <- list()
add <- function(src, line, text, sev, status) {
  cand[[length(cand) + 1L]] <<- data.frame(
    source = src, line = line, text = substr(gsub("[\t\r\n]", " ", text), 1,
                                             160),
    severity = sev, status = status, key6 = norm(text))
}
# T: triage rows
tri <- file.path("C:/Users/adf44/source/r/round-briefs/triage-087",
                 paste0("part-", c("A", "B", "C"), ".md"))
for (f in tri) {
  for (l in readLines(f, warn = FALSE)) {
    if (!startsWith(l, "| ")) next
    x <- trimws(strsplit(l, "|", fixed = TRUE)[[1]])
    if (length(x) < 6) next
    sev <- x[5]
    if (!grepl("^(silent-wrong|wrong-loud)", sev)) next
    add(paste0("T:", basename(f)), x[2], x[4], sev, "open (triage)")
  }
}
# item blocks of the backlog: start at a bold item, end at the next item
starts <- grep("^- (\\*\\*|(MEDIUM|LOW|HIGH|MAJOR)\\. \\*\\*)", bl)
sec_of <- function(i) {
  h <- grep("^## ", bl[seq_len(i)], value = TRUE)
  if (length(h)) h[length(h)] else ""
}
blk <- function(k) {
  e <- if (k < length(starts)) starts[k + 1] - 1 else length(bl)
  paste(bl[starts[k]:e], collapse = " ")
}
s88 <- grep("^## Filed at the 0.88.0 release", bl)
e88 <- grep("^## ", bl)
e88 <- min(e88[e88 > s88])
kw <- paste0("short|silent|lower maximum|local maxim|stops at|",
             "standard error|\\bSEs?\\b|runs? away")
for (k in seq_along(starts)) {
  i <- starts[k]
  b <- blk(k)
  closed <- grepl("CLOSED", b)
  sev <- regmatches(b, regexpr("HIGH|MEDIUM|LOW|MAJOR", b))
  sev <- if (length(sev)) sev else ""
  title <- sub("^- \\**", "", bl[i])
  if (i > s88 && i < e88) {
    add("S:0.88.0", i, paste(title, bl[i + 1]), sev,
        if (closed) "closed" else "open")
  } else if (!closed && grepl(kw, b, perl = TRUE) &&
             !grepl("^## Filed in design round d089", sec_of(i))) {
    add(paste0("K:", sub("^## ", "", sec_of(i))), i, paste(title, bl[i + 1]),
        sev, "open")
  }
}
cd <- do.call(rbind, cand)
con <- fc_read_tsv(file.path(fc_root(), "data", "considered.tsv"))
# T rows carry the backlog line at 259949fc: the item's title there is
# found again in today's backlog, which gives its line here
Sys.setenv(GIT_OPTIONAL_LOCKS = "0")
old <- system2("git", c("show", "259949fc:dev/test-backlog.md"), stdout = TRUE)
title_at <- function(lines, i) {
  st <- grep("^- ([*][*]|(MEDIUM|LOW|HIGH|MAJOR)[.] [*][*])", lines)
  s <- max(st[st <= i])
  paste(lines[s], lines[s + 1])
}
here_of <- function(txt) {
  k <- norm(txt)
  hit <- which(vapply(starts, function(i) norm(paste(bl[i], bl[i + 1])), "")
               == k)
  if (length(hit)) starts[hit[1]] else NA_integer_
}
for (j in which(startsWith(cd$source, "T:"))) {
  ln <- suppressWarnings(as.integer(cd$line[j]))
  if (is.na(ln)) next
  cd$line[j] <- here_of(title_at(old, ln))
}
# each considered row's block here: the block whose title shares the most
# leading words with the row's item text
title6 <- vapply(starts, function(i) norm(paste(bl[i], bl[i + 1])), "")
blk_of <- function(item) {
  w <- strsplit(norm(item), " ")[[1]]
  best <- NA_integer_; bn <- 2
  for (k in seq_along(starts)) {
    tw <- strsplit(title6[k], " ")[[1]]
    m <- 0
    while (m < min(length(w), length(tw)) && w[m + 1] == tw[m + 1]) m <- m + 1
    if (m > bn) { bn <- m; best <- starts[k] }
  }
  best
}
con$source_line <- vapply(con$item, blk_of, 0L)
cd$considered <- vapply(seq_len(nrow(cd)), function(i) {
  j <- which(con$source_line %in% as.integer(cd$line[i]))
  if (!length(j)) return("NOT CONSIDERED")
  v <- ifelse(nzchar(con$case_id[j]) & !is.na(con$case_id[j]), con$case_id[j],
              con$status[j])
  paste(unique(v), collapse = ";")
}, "")
# decisions for candidates no considered row covers, keyed by the first
# six words of the title (data/defect-decisions.tsv, written by the lane
# from the review's list; line_at_build is the line when it was written)
dec <- fc_read_tsv(file.path(fc_root(), "data", "defect-decisions.tsv"))
for (i in which(cd$considered == "NOT CONSIDERED")) {
  j <- which(dec$key6 == cd$key6[i])
  if (length(j)) {
    cd$considered[i] <- paste0(dec$decision[j[1]], ": ", dec$detail[j[1]])
  }
}
# the keyword source (K) is wider than the brief's sources: its candidates
# that no decision covers are listed and counted, not triaged
cd$considered[cd$considered == "NOT CONSIDERED" &
                startsWith(cd$source, "K:")] <- "K: keyword hit, not triaged"
fc_write_tsv(cd, file.path(fc_root(), "data", "defect-candidates.tsv"))
t <- table(substr(cd$source, 1, 1), sub(":.*", "", cd$considered))
cat("DEFECT CANDIDATES:", nrow(cd), "; not considered by source:\n")
print(t)
