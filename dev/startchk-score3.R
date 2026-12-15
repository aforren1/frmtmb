# Lane startchk: what the starts_disagree verdict alone (no move) caught
# on a [JOIN] run (default join-m2), against rellib-r31 (join-base), and,
# for a later run, every outcome that changed against join-m2 (or the
# run named second).
#   bash dev/fitcorpus/rscript.sh dev/startchk-score3.R [dir [ref]]
source("dev/startchk-corpus/lib.R")
a <- commandArgs(TRUE)
dir <- if (length(a)) a[1] else "dev/startchk-out/join-m2"
cat("run:", dir, "\n")
N <- fc_read_tsv(file.path(dir, "results.tsv"))
B <- fc_read_tsv("dev/startchk-out/join-base/results.tsv")
ref <- if (length(a) > 1) a[2] else "dev/startchk-out/join-m2"
M <- fc_read_tsv(file.path(ref, "results.tsv"))
key <- function(x) paste(x$id, x$k)
B <- B[match(key(N), key(B)), ]
M <- M[match(key(N), key(M)), ]
ran <- grepl("moved=", N$starts_ev)
mv <- grepl("moved=TRUE", N$starts_ev)
dis <- grepl("agree=FALSE", N$starts_ev)
tab <- function(x) paste(names(table(x)), table(x), sep = "=", collapse = " ")
cat("check ran", sum(ran), "moved", sum(mv), "agree FALSE", sum(dis),
    "agree FALSE without a move", sum(dis & !mv), "\n")
w <- dis & !mv
cat("disagree, no move: kind", tab(N$kind[w]), "\n")
cat("  outcome rellib-r31:", tab(B$outcome[w]), "\n")
cat("  outcome this run:", tab(N$outcome[w]), "\n")
cat("  tiers:", tab(N$cert_tier[w]), "\n")
sh <- w & grepl("^SHORT|^SE-WRONG", N$outcome)
cat("  short or SE-wrong here:", sum(sh), "\n")
for (i in which(sh)) cat(sprintf("    %-26s k %s %s -> %s | %s\n", N$id[i], N$k[i],
    B$outcome[i], N$outcome[i], N$starts_ev[i]))
ok <- w & grepl("^CORRECT", N$outcome)
cat("  CORRECT here (a warning on a right fit):", sum(ok), "of which warned only by the check:",
    sum(ok & B$outcome == "CORRECT-QUIET"), "\n")
gained <- w & grepl("SILENT", B$outcome) & !grepl("SILENT", N$outcome)
cat("  silent on rellib-r31, not silent here:", sum(gained), "\n")
for (i in which(gained)) cat(sprintf("    %-26s k %s %s -> %s\n", N$id[i], N$k[i], B$outcome[i], N$outcome[i]))
silent <- function(o) sum(o %in% c("SHORT-SILENT", "SE-WRONG-SILENT"))
cat("silent: this run", silent(N$outcome), basename(ref), silent(M$outcome),
    "rellib-r31", silent(B$outcome), "\n")
ch <- which(N$outcome != M$outcome)
cat("outcomes changed against", basename(ref), ":", length(ch), "\n")
for (i in ch) cat(sprintf("    %-26s k %s %s -> %s | %s\n", N$id[i], N$k[i],
    M$outcome[i], N$outcome[i], N$starts_ev[i]))
cat("SCORE3 DONE\n")
