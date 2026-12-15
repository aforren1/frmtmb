# Lane startchk: the evaluation cap, measured on a [JOIN] whose per-start
# record holds each start's evaluations and seconds (join-m6). Prints the
# starts at the cap (1000 evaluations) and their share of the check's
# time, and writes the replay plan: every draw with a capped start, all
# 16 starts, to be refitted with FC_CAP (dev/startchk-cap2-replay.sh).
#   plan:  bash dev/fitcorpus/rscript.sh dev/startchk-cap2.R plan <join> <jobs.txt>
#   score: bash dev/fitcorpus/rscript.sh dev/startchk-cap2.R score <join> <replay-dir>
a <- commandArgs(TRUE)
source("dev/startchk-corpus/lib.R")
cat("RTMB", as.character(utils::packageVersion("RTMB",
    lib.loc = "C:/Users/adf44/source/r/rellib-r31")), "\n")
N <- fc_read_tsv(file.path(a[2], "results.tsv"))
num <- function(x) suppressWarnings(as.numeric(x))
has <- !is.na(N$starts_runs) & nzchar(N$starts_runs) & N$starts_runs != "NA"
runs <- function(s) {
  p <- strsplit(strsplit(s, "|", fixed = TRUE)[[1]], ":", fixed = TRUE)
  f <- function(i) num(vapply(p, function(x) if (length(x) >= i) x[i] else NA_character_, ""))
  data.frame(evals = f(1), reach_at = f(2), conv = f(3), sec = f(4),
             value = f(5), admitted = f(6))
}
ev <- function(s, f) num(sub(paste0(".*(^|;)", f, "=([^;]*).*"), "\\2", s))
R <- lapply(N$starts_runs[has], runs)
H <- N[has, ]
capped <- lapply(R, function(r) which(r$evals >= 1000))
nc <- vapply(capped, length, 0L)
sec_all <- sum(vapply(R, function(r) sum(r$sec), 0))
sec_cap <- sum(unlist(Map(function(r, j) r$sec[j], R, capped)))
chk <- sum(ev(H$starts_ev, "s_starts") + ev(H$starts_ev, "s_read") +
             ev(H$starts_ev, "s_refit"), na.rm = TRUE)
if (identical(a[1], "plan")) {
  cat(sprintf("draws with a check: %d; starts: %d; at the cap (>= 1000 evaluations): %d starts on %d draws of %d cases\n",
              nrow(H), sum(vapply(R, nrow, 0L)), sum(nc), sum(nc > 0),
              length(unique(H$id[nc > 0]))))
  cat(sprintf("seconds: in all starts %.1f; in capped starts %.1f (%.3f of the starts, %.3f of the check's %.1f s)\n",
              sec_all, sec_cap, sec_cap / sec_all, sec_cap / chk, chk))
  for (i in which(nc > 0)) {
    r <- R[[i]]; j <- capped[[i]]
    fit_v <- num(H$starts_vfit[i])
    cat(sprintf("  %s k%s %s: capped starts %s; codes %s; their ends minus the fit %s; %.1f s\n",
                H$id[i], H$k[i], H$outcome[i], paste(j, collapse = ","),
                paste(r$conv[j], collapse = ","),
                paste(sprintf("%.4g", r$value[j] - fit_v), collapse = ","),
                sum(r$sec[j])))
  }
  jobs <- tapply(paste0(H$k[nc > 0], ":16"), H$id[nc > 0], paste,
                 collapse = ",")
  writeLines(paste(names(jobs), jobs), a[3])
  cat("CAP2 PLAN DONE\n")
  quit(save = "no")
}
X <- fc_read_tsv(file.path(a[3], "results.tsv"))
key <- function(x) paste(x$id, x$k)
M <- N[match(key(X), key(N)), ]
right <- function(x) x %in% c("CORRECT-QUIET", "CORRECT-WARNED")
atmax <- function(x) right(x) | x %in% c("SE-WRONG-WARNED", "SE-WRONG-SILENT")
sil <- function(x) x %in% c("SHORT-SILENT", "SE-WRONG-SILENT")
cat(sprintf("replayed draws %d (cap 2000) against %s\n", nrow(X), a[2]))
cat(sprintf("  right %d -> %d | at max %d -> %d | silent %d -> %d\n",
            sum(right(M$outcome)), sum(right(X$outcome)),
            sum(atmax(M$outcome)), sum(atmax(X$outcome)),
            sum(sil(M$outcome)), sum(sil(X$outcome))))
sec_old <- sec_new <- 0
for (i in seq_len(nrow(X))) {
  r0 <- runs(M$starts_runs[i]); r1 <- runs(X$starts_runs[i])
  sec_old <- sec_old + sum(r0$sec); sec_new <- sec_new + sum(r1$sec)
  j <- which(r0$evals >= 1000)
  same <- identical(M$outcome[i], X$outcome[i]) &&
    identical(M$wcls[i], X$wcls[i]) && identical(M$cert_level[i], X$cert_level[i])
  cat(sprintf("  %s k%s: %s -> %s | level %s -> %s | moved %s -> %s, gain %s -> %s | capped starts %s: evals %s -> %s, end minus fit %s -> %s%s\n",
              X$id[i], X$k[i], M$outcome[i], X$outcome[i], M$cert_level[i],
              X$cert_level[i], sub(".*moved=([^;]*).*", "\\1", M$starts_ev[i]), sub(".*moved=([^;]*).*", "\\1", X$starts_ev[i]),
              sub(".*gain=([^;]*).*", "\\1", M$starts_ev[i]),
              sub(".*gain=([^;]*).*", "\\1", X$starts_ev[i]),
              paste(j, collapse = ","), paste(r0$evals[j], collapse = ","),
              paste(r1$evals[j], collapse = ","),
              paste(sprintf("%.4g", r0$value[j] - num(M$starts_vfit[i])), collapse = ","),
              paste(sprintf("%.4g", r1$value[j] - num(X$starts_vfit[i])), collapse = ","),
              if (same) "" else "  CHANGED"))
}
cat(sprintf("seconds in the replayed draws' starts: %.1f at 1000, %.1f at 2000\n",
            sec_old, sec_new))
cat("CAP2 SCORE DONE\n")
