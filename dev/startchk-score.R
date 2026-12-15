# Lane startchk: the [JOIN] acceptance numbers (no fit). Reads the two
# arms of drive1 and the timing rows; scores by lane base3's definitions
# (dev/base3-tables.R in its worktree): right = CORRECT-QUIET or
# CORRECT-WARNED; at the maximum in value = right or SE-WRONG-*; silent =
# SHORT-SILENT or SE-WRONG-SILENT.
#   bash dev/fitcorpus/rscript.sh dev/startchk-score.R [new-dir] [base-dir] [timing-dir]
a <- commandArgs(TRUE)
nd <- if (length(a) >= 1) a[1] else "dev/startchk-out/join-new"
bd <- if (length(a) >= 2) a[2] else "dev/startchk-out/join-base"
td <- if (length(a) >= 3) a[3] else "dev/startchk-out/timing"
source("dev/startchk-corpus/lib.R")
num <- function(x) suppressWarnings(as.numeric(x))

hdr <- function(dir) {
  lf <- list.files(file.path(dir, "logs"), "[.]log$", full.names = TRUE)
  lf <- lf[basename(lf) != "bind.log"]
  l <- unlist(lapply(lf, function(f) grep("^(RTMB|frmtmb) ", readLines(f),
                                          value = TRUE)))
  r <- sub("^RTMB ([^ ]+) .*", "\\1", grep("^RTMB", l, value = TRUE))
  f <- sub("^frmtmb ([^ ]+) at ([^ ]+) *$", "\\1 \\2",
           grep("^frmtmb", l, value = TRUE))
  cat(sprintf("%s: %d logs; RTMB %s; frmtmb %s\n", dir, length(lf),
              paste(names(table(r)), table(r), sep = " x", collapse = ", "),
              paste(names(table(f)), table(f), sep = " x", collapse = ", ")))
}
hdr(nd)
hdr(bd)

N <- fc_read_tsv(file.path(nd, "results.tsv"))
B <- fc_read_tsv(file.path(bd, "results.tsv"))
key <- function(x) paste(x$id, x$k)
N <- N[match(key(B), key(N)), ]
stopifnot(identical(key(N), key(B)))
kind <- B$kind
k <- num(B$k)
jd <- kind == "DEFECT" & k <= 4
jc <- kind == "CONTROL" & k == 0
jn <- kind == "NOREPRO" & k == 0
right <- function(x) x %in% c("CORRECT-QUIET", "CORRECT-WARNED")
atmax <- function(x) right(x) | x %in% c("SE-WRONG-WARNED", "SE-WRONG-SILENT")
sil <- function(x) x %in% c("SHORT-SILENT", "SE-WRONG-SILENT")

cat("\n== [JOIN] sample: DEFECT draws 0 to 4, CONTROL draw 0\n")
for (nm in c("rellib-r31", "this build")) {
  x <- if (nm == "this build") N$outcome else B$outcome
  cat(sprintf(paste0("%s: DEFECT draws %d; right %d; at the maximum in value %d; ",
                     "silent %d; controls %d, quiet %d; REF-BEATEN DEFECT %d, ",
                     "CONTROL %d; ERROR %d\n"),
              nm, sum(jd), sum(right(x[jd])), sum(atmax(x[jd])),
              sum(sil(x[jd])), sum(jc), sum(x[jc] == "CORRECT-QUIET"),
              sum(x[jd] == "REF-BEATEN"), sum(x[jc] == "REF-BEATEN"),
              sum(x[jd | jc | jn] == "ERROR")))
}
cat("\n[JOIN] DEFECT outcomes:\n")
lv <- sort(unique(c(B$outcome[jd], N$outcome[jd])))
print(rbind(`rellib-r31` = table(factor(B$outcome[jd], lv)),
            `this build` = table(factor(N$outcome[jd], lv))))
cat("\ncontrols not CORRECT-QUIET on this build:",
    paste(N$id[jc & N$outcome != "CORRECT-QUIET"], collapse = ", "), "\n")
for (nm in c("rellib-r31", "this build")) {
  x <- if (nm == "this build") N else B
  s <- jd & sil(x$outcome)
  t <- table(paste(x$id[s], x$outcome[s]))
  cat(sprintf("silent DEFECT draws, %s (%d): %s\n", nm, sum(s),
              paste(names(t), t, sep = " x", collapse = "; ")))
}
cat("NOREPRO draw 0 (base -> this build):\n")
for (i in which(jn)) cat(sprintf("  %s %s -> %s\n", B$id[i], B$outcome[i],
                                 N$outcome[i]))

# a draw is worse when it loses right, loses the maximum, turns silent,
# a draw that was CORRECT-QUIET is no longer (a false alarm), or it turns
# REF-BEATEN or ERROR
wo <- (right(B$outcome) & !right(N$outcome)) |
  (atmax(B$outcome) & !atmax(N$outcome)) |
  (!sil(B$outcome) & sil(N$outcome)) |
  (B$outcome == "CORRECT-QUIET" &
     N$outcome != "CORRECT-QUIET") |
  (!B$outcome %in% c("REF-BEATEN", "ERROR") &
     N$outcome %in% c("REF-BEATEN", "ERROR"))
ch <- B$outcome != N$outcome
show <- function(w, title) {
  cat(sprintf("\n== %s: %d draws\n", title, sum(w)))
  for (i in which(w)) {
    cat(sprintf("%s k%d %s: %s -> %s | tier %s level %s | wcls %s | gap %.4g -> %.4g | starts %s\n",
                B$id[i], k[i], kind[i], B$outcome[i], N$outcome[i],
                N$cert_tier[i], N$cert_level[i], N$wcls[i], num(B$gap[i]),
                num(N$gap[i]), N$starts_ev[i]))
  }
}
show(wo & (jd | jc | jn), "[JOIN] draws worse than rellib-r31")
show(ch & !wo & (jd | jc | jn), "[JOIN] draws changed, not worse")

cat("\n== start check on this build ([JOIN])\n")
j <- jd | jc | jn
ran <- !is.na(N$starts_ev) & nzchar(N$starts_ev) & N$starts_ev != "NA" & j
cat(sprintf("ran on %d draws (DEFECT %d, CONTROL %d, NOREPRO %d); tiers of [JOIN] draws: %s\n",
            sum(ran), sum(ran & jd), sum(ran & jc), sum(ran & jn),
            paste(names(table(N$cert_tier[j])), table(N$cert_tier[j]),
                  sep = "=", collapse = " ")))
ev <- N$starts_ev[ran]
cat(sprintf("moved %d; refit kept %d, failed %d, lost %d; agree FALSE %d\n",
            sum(grepl("moved=TRUE", ev)), sum(grepl("refit=kept", ev)),
            sum(grepl("refit=failed", ev)), sum(grepl("refit=lost", ev)),
            sum(grepl("agree=FALSE", ev))))
cat("levels of [JOIN] draws on this build:",
    paste(names(table(N$cert_level[j])), table(N$cert_level[j]), sep = "=",
          collapse = " "), "\n")

cat("\n== cost (interleaved, draw 0, this build: b = as shipped, a and c = check off)\n")
tf <- list.files(td, "[.]tsv$", full.names = TRUE)
T <- do.call(rbind, lapply(tf, fc_read_tsv))
for (v in c("a", "b", "c", "control", "cost", "s_starts", "s_read", "s_refit"))
  T[[v]] <- num(T[[v]])
T$ran <- T$ran %in% c("TRUE", TRUE)
T$frm <- pmin(T$a, T$c)
g <- T$ran
cc <- T$kind == "CONTROL"
cat(sprintf("timed %d cases; check ran on %d (gated); CONTROL %d (of which gated %d)\n",
            nrow(T), sum(g), sum(cc), sum(cc & g)))
cat(sprintf("frm()/frm() control a/c: median %.3f, range %.3f to %.3f\n",
            stats::median(T$control), min(T$control), max(T$control)))
cat(sprintf("gated: summed %.3f (limit %.3f); median %.3f (limit %.3f)\n",
            sum(T$b[g]) / sum(T$frm[g]), 3.35 * 1.5,
            stats::median(T$cost[g]), 3.43 * 1.5))
cat(sprintf("controls: summed %.3f (limit %.3f); median %.3f\n",
            sum(T$b[cc]) / sum(T$frm[cc]), 2.06 * 1.5,
            stats::median(T$cost[cc])))
cat(sprintf("gated seconds: fit (check off) %.2f, as shipped %.2f; check parts: starts %.2f, read %.2f, refit %.2f\n",
            sum(T$frm[g]), sum(T$b[g]), sum(T$s_starts[g]),
            sum(T$s_read[g]), sum(T$s_refit[g])))
o <- order(-T$cost)
cat("highest cost (gated):\n")
for (i in head(o[g[o]], 10)) cat(sprintf("  %-28s %-8s cost %.2f fit %.3fs shipped %.3fs starts %.3f read %.3f refit %.3f moved %s\n",
                                       T$id[i], T$kind[i], T$cost[i], T$frm[i], T$b[i],
                                       T$s_starts[i], T$s_read[i], T$s_refit[i], T$moved[i]))
cat("STARTCHK SCORE DONE\n")
