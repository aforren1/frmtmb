# Lane startchk: what an evaluation cap on the start runs would cut, read
# from the per-start traces of an uncapped [JOIN] run (column starts_runs:
# evals:reach_at:conv:sec per start; reach_at is the first evaluation
# within 1e-3 of the fit's value on the user tape). No fit.
#   bash dev/fitcorpus/rscript.sh dev/startchk-cap.R [join-dir]
a <- commandArgs(TRUE)
jd <- if (length(a)) a[1] else "dev/startchk-out/join-m"
source("dev/startchk-corpus/lib.R")
x <- fc_read_tsv(file.path(jd, "results.tsv"))
x <- x[!is.na(x$starts_runs) & nzchar(x$starts_runs) & x$starts_runs != "NA", ]
cat(sprintf("draws with a start check: %d (cases %d)\n", nrow(x),
            length(unique(x$id))))
S <- do.call(rbind, lapply(seq_len(nrow(x)), function(i) {
  p <- strsplit(strsplit(x$starts_runs[i], "|", fixed = TRUE)[[1]], ":",
                fixed = TRUE)
  data.frame(id = x$id[i], k = x$k[i], kind = x$kind[i],
             moved = grepl("moved=TRUE", x$starts_ev[i]),
             evals = as.integer(vapply(p, `[`, "", 1)),
             reach_at = suppressWarnings(as.integer(vapply(p, `[`, "", 2))),
             conv = suppressWarnings(as.integer(vapply(p, `[`, "", 3))),
             sec = as.numeric(vapply(p, `[`, "", 4)))
}))
cat(sprintf("starts: %d; evaluations: median %g, 90%% %g, max %d; at the 1000 limit %d\n",
            nrow(S), stats::median(S$evals), stats::quantile(S$evals, 0.9),
            max(S$evals), sum(S$evals >= 1000)))
r <- S$reach_at[!is.na(S$reach_at)]
cat(sprintf("starts within 1e-3 of the fit: %d; first evaluation there: median %g, 99%% %g, max %d\n",
            length(r), stats::median(r), stats::quantile(r, 0.99), max(r)))
cat("largest first-reach evaluations (id k evals reach_at):\n")
o <- order(-S$reach_at)
for (i in head(o[!is.na(S$reach_at[o])], 12)) {
  cat(sprintf("  %s k%s %d %d\n", S$id[i], S$k[i], S$evals[i], S$reach_at[i]))
}
cat(sprintf("seconds in starts: %.1f; in starts that never came within 1e-3: %.1f\n",
            sum(S$sec), sum(S$sec[is.na(S$reach_at)])))
cat("\ncap  starts-cut reaching-starts-lost draws-losing-a-reach seconds-left (proportional)\n")
key <- paste(S$id, S$k)
for (C in c(50, 75, 100, 150, 200, 300, 400, 500, 1000)) {
  cut <- S$evals > C
  lost <- !is.na(S$reach_at) & S$reach_at > C
  dl <- length(unique(key[lost]))
  left <- sum(ifelse(cut, S$sec * C / S$evals, S$sec))
  cat(sprintf("%4d %6d %6d %6d %8.1f\n", C, sum(cut), sum(lost), dl, left))
}
cat("\nper case, seconds in starts and their evaluations (top 12 by seconds):\n")
ag <- stats::aggregate(cbind(sec, evals) ~ id, S, sum)
ag <- ag[order(-ag$sec), ]
n_dr <- table(paste(x$id))
for (i in head(seq_len(nrow(ag)), 12)) {
  cat(sprintf("  %-28s %7.1fs over %d draws, %d evals\n", ag$id[i], ag$sec[i],
              n_dr[[ag$id[i]]], ag$evals[i]))
}
cat("STARTCHK CAP DONE\n")
