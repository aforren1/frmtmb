# The full fit corpus on the 0.89.0 build against 0.88.0's baseline, by
# the corpus's own outcome classes, measured against design section 7,
# round R1, "Acceptance".
#   Rscript dev/rel089-corpus-score.R <run dir r30> <control run dir r29>
# Run from the release tree's root. <run dir r30>/results.tsv holds every
# DEFECT, CONTROL and NOREPRO draw on rellib-r30; <control run dir r29>
# the CONTROL draws on rellib-r29, run in the same driver for the cost.
# The baseline is dev/fitcorpus/data/baseline-088.tsv.
a <- commandArgs(TRUE)
source("dev/fitcorpus/lib.R")
new <- fc_read_tsv(file.path(a[1], "results.tsv"))
base <- fc_read_tsv("dev/fitcorpus/data/baseline-088.tsv")
old29 <- fc_read_tsv(file.path(a[2], "results.tsv"))
key <- function(x) paste(x$id, x$k)
num <- function(x) suppressWarnings(as.numeric(x))
cat("rows: baseline", nrow(base), " r30", nrow(new), " r29 controls", nrow(old29), "\n")
m <- match(key(base), key(new))
cat("baseline draws missing from the r30 run:", sum(is.na(m)), "\n")
b <- base$outcome
n <- new$outcome[m]
kind <- base$kind
lv <- sort(unique(c(b, n[!is.na(n)])))
for (kd in c("DEFECT", "CONTROL", "NOREPRO")) {
  cat("\n== outcomes,", kd, "\n")
  print(rbind(`0.88.0` = table(factor(b[kind == kd], levels = lv)),
              `0.89.0` = table(factor(n[kind == kd], levels = lv))))
}
sil <- function(x) x %in% c("SHORT-SILENT", "SE-WRONG-SILENT")
d <- kind == "DEFECT"
cat("\n== acceptance (design section 7, round R1)\n")
cat(sprintf("silent wrong DEFECT draws: 0.88.0 %d  0.89.0 %d  (limit 120)\n",
            sum(sil(b) & d), sum(sil(n) & d)))
cs_old <- unique(base$id[sil(b) & d]); cs_new <- unique(base$id[sil(n) & d])
cat(sprintf("cases with a silent draw: 0.88.0 %d  0.89.0 %d of %d  (limit 6)\n",
            length(cs_old), length(cs_new), length(unique(base$id[d]))))
join <- (d & num(base$k) <= 4) | (kind == "CONTROL" & num(base$k) == 0)
cat("\n[JOIN] outcomes, DEFECT draws 0 to 4\n")
print(rbind(`0.88.0` = table(factor(b[d & join], levels = lv)),
            `0.89.0` = table(factor(n[d & join], levels = lv))))
cat(sprintf("[JOIN] silent DEFECT draws: 0.88.0 %d  0.89.0 %d  (limit 30)\n",
            sum(sil(b) & d & join), sum(sil(n) & d & join)))
tr <- function(x) as.character(x) %in% "TRUE"
w_new <- tr(new$warned[m])
cat(sprintf("controls warned: 0.88.0 %d  0.89.0 %d of %d; [JOIN] %d of %d\n",
            sum(kind == "CONTROL" & tr(base$warned)), sum(kind == "CONTROL" & w_new),
            sum(kind == "CONTROL"), sum(kind == "CONTROL" & join & w_new),
            sum(kind == "CONTROL" & join)))
cat("\n== silent DEFECT draws by case (0.88.0 / 0.89.0)\n")
for (i in sort(union(cs_old, cs_new))) {
  s <- base$id == i
  cat(sprintf("  %-28s %2d / %2d of %d\n", i, sum(sil(b) & s), sum(sil(n) & s), sum(s)))
}
cat("\n== the 0.88.0 silent draws now warned or right: outcome and level classes\n")
fix <- sil(b) & d & !sil(n)
if (any(fix)) {
  print(table(paste(base$id[fix], n[fix], new$wcls[m][fix])))
}
cat("\n== draws worse than 0.88.0 (rank: right 0, right-warned 1, wrong-warned 2, silent 3)\n")
rk <- c(`CORRECT-QUIET` = 0, `CORRECT-REFUSED` = 0, `WRONG-REFUSED-RIGHTLY` = 0,
        `CORRECT-WARNED` = 1, `SHORT-WARNED` = 2, `SE-WRONG-WARNED` = 2,
        `SHORT-SILENT` = 3, `SE-WRONG-SILENT` = 3)
ro <- rk[b]; rn <- rk[n]
worse <- !is.na(ro) & !is.na(rn) & rn > ro
cat("worse:", sum(worse), "\n")
if (any(worse)) {
  print(data.frame(id = base$id[worse], k = base$k[worse], old = b[worse],
                   new = n[worse], wcls = new$wcls[m][worse]), row.names = FALSE)
}
other <- (is.na(ro) | is.na(rn)) & b != n
cat("changes into or out of a class without a rank (UNSCORED, REF-BEATEN, ERROR):",
    sum(other, na.rm = TRUE), "\n")
if (any(other, na.rm = TRUE)) {
  o <- which(other)
  print(data.frame(id = base$id[o], k = base$k[o], old = b[o], new = n[o]),
        row.names = FALSE)
}
cat("\n== cost: summed frm() seconds on the controls, same driver\n")
ctl <- new[new$kind == "CONTROL", ]
mm <- match(key(ctl), key(old29))
ok <- !is.na(mm)
fs_new <- num(ctl$fit_sec[ok]); fs_old <- num(old29$fit_sec[mm[ok]])
z0 <- num(ctl$k[ok]) == 0
cat(sprintf("3020 controls (matched %d): r29 %.2f s  r30 %.2f s  ratio %.4f; median per draw ratio %.4f\n",
            sum(ok), sum(fs_old), sum(fs_new), sum(fs_new) / sum(fs_old),
            stats::median(fs_new / fs_old)))
cat(sprintf("[JOIN] 151 controls at draw 0 (matched %d): r29 %.3f s  r30 %.3f s  ratio %.4f\n",
            sum(z0), sum(fs_old[z0]), sum(fs_new[z0]), sum(fs_new[z0]) / sum(fs_old[z0])))
bc <- base[base$kind == "CONTROL", ]
cat(sprintf("for reference, the baseline's own run: %.2f s summed\n", sum(num(bc$fit_sec))))
cat("SCORE DONE\n")
