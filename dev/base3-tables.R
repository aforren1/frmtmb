# Lane base3's tables (no fit): row check, outcome table, the draws whose
# class differs from baseline-088 with 0.88.0 on RTMB 3.0, the [JOIN]
# acceptance numbers of round R2, the multi-outcome cases, and the time.
#   Rscript dev/base3-tables.R
# Run from the worktree root. Reads dev/fitcorpus/data/baseline-088.tsv,
# dev/base3-out/r31/results.tsv, dev/base3-out/r88on31/results.tsv.
source("dev/base3-corpus/lib.R")
base <- fc_read_tsv("dev/fitcorpus/data/baseline-088.tsv")
r31 <- fc_read_tsv("dev/base3-out/r31/results.tsv")
r88 <- fc_read_tsv("dev/base3-out/r88on31/results.tsv")
num <- function(x) suppressWarnings(as.numeric(x))
key <- function(x) paste(x$id, x$k)
tr <- function(x) as.character(x) %in% "TRUE"

cat("== rows\n")
cat(sprintf("baseline-088 %d rows, %d cases; r31 %d rows, %d cases\n",
            nrow(base), length(unique(base$id)), nrow(r31), length(unique(r31$id))))
cat(sprintf("baseline draws missing from r31: %d; r31 draws not in baseline: %d\n",
            sum(!key(base) %in% key(r31)), sum(!key(r31) %in% key(base))))
cat(sprintf("columns identical and in order: %s (%d)\n",
            identical(names(base), names(r31)), length(names(r31))))
st <- table(r31$status)
cat("r31 status:", paste(names(st), st, sep = "=", collapse = " "), "\n")
cat(sprintf("r31 ERROR outcomes: %d\n", sum(r31$outcome == "ERROR")))

m <- match(key(base), key(r31))
b <- base$outcome; n <- r31$outcome[m]; kind <- base$kind
lv <- sort(unique(c(b, n, r88$outcome)))
cat("\n== outcomes by kind (draws)\n")
for (kd in c("DEFECT", "CONTROL", "NOREPRO")) {
  cat("--", kd, "\n")
  print(rbind(`baseline-088` = table(factor(b[kind == kd], levels = lv)),
              `0.89.1 r31` = table(factor(n[kind == kd], levels = lv))))
}
sil <- function(x) x %in% c("SHORT-SILENT", "SE-WRONG-SILENT")
d <- kind == "DEFECT"; ct <- kind == "CONTROL"
cat(sprintf("\nsilent DEFECT draws: baseline-088 %d, 0.89.1 r31 %d (SHORT-SILENT %d, SE-WRONG-SILENT %d)\n",
            sum(sil(b) & d), sum(sil(n) & d), sum(n[d] == "SHORT-SILENT"),
            sum(n[d] == "SE-WRONG-SILENT")))
cs_b <- sort(unique(base$id[sil(b) & d])); cs_n <- sort(unique(base$id[sil(n) & d]))
cat(sprintf("DEFECT cases with a silent draw: baseline-088 %d, 0.89.1 r31 %d of %d\n",
            length(cs_b), length(cs_n), length(unique(base$id[d]))))
cat("  0.89.1 r31:", paste(cs_n, collapse = ", "), "\n")
w31 <- tr(r31$warned[m])
cat(sprintf("controls warned: baseline-088 %d, 0.89.1 r31 %d of %d; policy class only (r31): %d\n",
            sum(ct & tr(base$warned)), sum(ct & w31), sum(ct),
            sum(ct & !w31 & !is.na(r31$policy_wcls[m]) & nzchar(r31$policy_wcls[m]) & r31$policy_wcls[m] != "NA")))
cat(sprintf("controls not CORRECT-QUIET (r31): %d; REF-BEATEN outcomes (r31, all kinds): %d\n",
            sum(ct & n != "CORRECT-QUIET"), sum(n == "REF-BEATEN")))

cat("\n== draws whose outcome differs from baseline-088 (library or code)\n")
dif <- which(b != n)
m88 <- match(key(base)[dif], key(r88))
o88 <- r88$outcome[m88]
why <- ifelse(is.na(o88), "NOT RUN",
       ifelse(o88 == n[dif], "library",
       ifelse(o88 == b[dif], "code", "library and code")))
tab <- data.frame(case = base$id[dif], draw = base$k[dif], baseline_088 = b[dif],
                  r088_rtmb3 = o88, r089_1_rtmb3 = n[dif], moved_by = why)
tab <- tab[order(tab$case, num(tab$draw)), ]
cat(sprintf("differing draws %d in %d cases; moved_by: %s\n", nrow(tab),
            length(unique(tab$case)),
            paste(names(table(why)), table(why), sep = "=", collapse = " ")))
cat("| case | draw | baseline-088 | 0.88.0 on RTMB 3.0 | 0.89.1 on RTMB 3.0 | moved by |\n")
cat("|---|---|---|---|---|---|\n")
cat(sprintf("| %s | %s | %s | %s | %s | %s |\n", tab$case, tab$draw, tab$baseline_088,
            tab$r088_rtmb3, tab$r089_1_rtmb3, tab$moved_by), sep = "")
cat("\nper case, moved_by counts:\n")
print(table(tab$case, tab$moved_by))
# 0.88.0 on RTMB 3.0 against baseline-088 on every draw of the 7 cases
mb <- match(key(r88), key(base))
cat(sprintf("\n0.88.0 on RTMB 3.0 vs baseline-088 on the %d rerun draws: same %d, differ %d\n",
            nrow(r88), sum(r88$outcome == base$outcome[mb]),
            sum(r88$outcome != base$outcome[mb])))
m31 <- match(key(r88), key(r31))
cat(sprintf("0.88.0 on RTMB 3.0 vs 0.89.1 on RTMB 3.0 on those draws: same %d, differ %d\n",
            sum(r88$outcome == r31$outcome[m31]), sum(r88$outcome != r31$outcome[m31])))

cat("\n== [JOIN] sample: DEFECT draws 0 to 4, CONTROL draw 0\n")
jd <- d & num(base$k) <= 4; jc <- ct & num(base$k) == 0
right <- function(x) x %in% c("CORRECT-QUIET", "CORRECT-WARNED")
atmax <- function(x) right(x) | x %in% c("SE-WRONG-WARNED", "SE-WRONG-SILENT")
# 0.88.0 on RTMB 3.0: baseline-088 with the rows of the 7 rerun cases
# replaced by r88on31's. Assumption: the other 192 cases, not refit on
# 0.88.0, keep baseline-088's outcome on RTMB 3.0 (their 0.89.1 outcome on
# RTMB 3.0 equals baseline-088's on every draw).
o88 <- b
h88 <- match(key(base), key(r88))
o88[!is.na(h88)] <- r88$outcome[h88[!is.na(h88)]]
cat(sprintf("0.88.0 on RTMB 3.0 arm: %d draws from r88on31 (%d cases), %d from baseline-088\n",
            sum(!is.na(h88)), length(unique(base$id[!is.na(h88)])), sum(is.na(h88))))
for (nm in c("baseline-088", "0.88.0 on RTMB 3.0", "0.89.1 r31")) {
  x <- switch(nm, `baseline-088` = b, `0.88.0 on RTMB 3.0` = o88, n)
  cat(sprintf(paste0("%s: DEFECT draws %d; right %d; at the maximum in value %d; ",
                     "silent %d; controls %d, quiet %d; REF-BEATEN DEFECT %d, CONTROL %d\n"),
              nm, sum(jd), sum(right(x[jd])), sum(atmax(x[jd])), sum(sil(x[jd])),
              sum(jc), sum(x[jc] == "CORRECT-QUIET"), sum(x[jd] == "REF-BEATEN"),
              sum(x[jc] == "REF-BEATEN")))
}
cat("[JOIN] DEFECT outcomes:\n")
print(rbind(`baseline-088` = table(factor(b[jd], levels = lv)),
            `0.88.0 RTMB 3.0` = table(factor(o88[jd], levels = lv)),
            `0.89.1 r31` = table(factor(n[jd], levels = lv))))

cat("\n== the 7 multi-outcome DEFECT cases of baseline-088\n")
oc <- function(x, s) { t <- table(x[s]); paste(names(t), t, sep = "=", collapse = " ") }
multi <- names(which(tapply(b, base$id, function(z) length(unique(z))) > 1))
multi31 <- names(which(tapply(n, base$id, function(z) length(unique(z))) > 1))
cat(sprintf("cases with more than one outcome: baseline-088 %d, r31 %d\n",
            length(multi), length(multi31)))
cat("| case | baseline-088 | 0.89.1 on rellib-r31 |\n|---|---|---|\n")
for (i in multi) cat(sprintf("| %s | %s | %s |\n", i, oc(b, base$id == i), oc(n, base$id == i)))
cat("r31 multi-outcome cases:", paste(multi31, collapse = ", "), "\n")

cat("\n== time (wall seconds summed over draws)\n")
for (nm in c("fit_sec", "post_sec")) {
  cat(sprintf("%s: baseline-088 %.0f, r31 %.0f\n", nm, sum(num(base[[nm]]), na.rm = TRUE),
              sum(num(r31[[nm]][m]), na.rm = TRUE)))
}
cat(sprintf("controls fit_sec: baseline-088 %.1f, r31 %.1f, ratio %.3f\n",
            sum(num(base$fit_sec[ct])), sum(num(r31$fit_sec[m][ct])),
            sum(num(r31$fit_sec[m][ct])) / sum(num(base$fit_sec[ct]))))
cat("TABLES DONE\n")
