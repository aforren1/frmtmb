# Lane startchk: what levers on the start check's cost would save and
# what they could lose on the [JOIN], read from a run's per-start traces
# (column starts_runs: evals:reach_at:conv:sec per start, in launch
# order; reach_at is the first evaluation at or below the fit's value
# plus 1e-3, so a start that ended higher has one). No fit. A draw that
# moved is "at risk" under a lever when the lever cuts or skips a start
# with a reach_at: the trace does not say which of those ended higher.
# Worst case: every draw at risk loses its move and reads as on
# rellib-r31 (join-base, no check). Best case: a move is kept while one
# start with a reach_at is still run in full.
#   bash dev/fitcorpus/rscript.sh dev/startchk-levers.R [join-dir]
a <- commandArgs(TRUE)
jd_ <- if (length(a)) a[1] else "dev/startchk-out/join-m3"
source("dev/startchk-corpus/lib.R")
N <- fc_read_tsv(file.path(jd_, "results.tsv"))
B <- fc_read_tsv("dev/startchk-out/join-base/results.tsv")
key <- function(x) paste(x$id, x$k)
B <- B[match(key(N), key(B)), ]
cat("run:", jd_, "\n")
right <- function(x) x %in% c("CORRECT-QUIET", "CORRECT-WARNED")
atmax <- function(x) right(x) | x %in% c("SE-WRONG-WARNED", "SE-WRONG-SILENT")
sil <- function(x) x %in% c("SHORT-SILENT", "SE-WRONG-SILENT")
jd <- N$kind == "DEFECT" & N$k <= 4
tally <- function(o) sprintf("right %d, at max %d, silent %d", sum(right(o[jd])),
                             sum(atmax(o[jd])), sum(sil(o[jd])))
has <- !is.na(N$starts_runs) & nzchar(N$starts_runs) & N$starts_runs != "NA"
runs <- lapply(seq_len(nrow(N)), function(i) {
  if (!has[i]) return(NULL)
  p <- strsplit(strsplit(N$starts_runs[i], "|", fixed = TRUE)[[1]], ":", fixed = TRUE)
  data.frame(evals = as.integer(vapply(p, `[`, "", 1)),
             reach_at = suppressWarnings(as.integer(vapply(p, `[`, "", 2))),
             sec = as.numeric(vapply(p, `[`, "", 4)))
})
moved <- grepl("moved=TRUE", N$starts_ev)
cat(sprintf("draws with a check %d, moved %d; seconds in starts %.1f\n", sum(has),
            sum(moved), sum(vapply(runs, function(r) if (is.null(r)) 0 else sum(r$sec), 0))))
cat("as run:", tally(N$outcome), "\n\n")
# a lever: for each draw's runs, the fraction of each start kept (0 skipped,
# 1 in full, between: cut at that share of its evaluations)
lever <- function(name, keep) {
  saved <- 0
  worst <- best <- N$outcome
  nrisk <- 0
  for (i in which(has)) {
    r <- runs[[i]]
    kf <- keep(r)
    saved <- saved + sum(r$sec * (1 - kf))
    cand <- !is.na(r$reach_at)
    if (moved[i] && any(kf < 1 & cand)) {
      nrisk <- nrisk + 1
      worst[i] <- B$outcome[i]
      if (!any(kf == 1 & cand)) best[i] <- B$outcome[i]
    }
  }
  cat(sprintf("%-34s saves %7.1f s | moved draws at risk %3d | worst: %s | best: %s\n",
              name, saved, nrisk, tally(worst), tally(best)))
}
for (C in c(100, 200, 300, 500)) {
  lever(sprintf("eval cap %d", C), function(r) ifelse(r$evals > C, C / r$evals, 1))
}
for (kk in c(4, 8, 12)) {
  lever(sprintf("k = %d", kk), function(r) as.numeric(seq_len(nrow(r)) <= kk))
}
for (m in c(2, 3, 4)) {
  lever(sprintf("stop after %d starts reach the fit", m), function(r) {
    hit <- cumsum(!is.na(r$reach_at))
    stop_at <- which(hit >= m)[1]
    if (is.na(stop_at)) rep(1, nrow(r)) else as.numeric(seq_len(nrow(r)) <= stop_at)
  })
}
for (m in c(2, 4)) {
  lever(sprintf("stop if the first %d starts all reach", m), function(r) {
    if (nrow(r) > m && all(!is.na(r$reach_at[seq_len(m)]))) {
      as.numeric(seq_len(nrow(r)) <= m)
    } else rep(1, nrow(r))
  })
}
cat("LEVERS DONE\n")
