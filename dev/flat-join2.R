# Lane flat, punch list: the [CERT 6.4] counts on the punch-list build
# (dev/flat-out/accept2/, dev/flat-accept2-driver.sh) and, draw by draw,
# against the first build's rows (dev/flat-out/accept/): flags lost or
# gained, draws moved to run = FALSE by the asymmetry bound (by cohort),
# the asymmetry of the flagged draws, and the gp names. Cohorts as
# dev/flat-join.R (lane dcert's dev/dcert-rev-1b-alt.R). No fit.
#   Rscript dev/flat-join2.R > dev/flat-join2.log
setwd("C:/Users/adf44/source/r/frmtmb-wt-flat")
n <- function(x) suppressWarnings(as.numeric(x))
rd <- function(g) do.call(rbind, lapply(Sys.glob(g), read.delim,
                                        stringsAsFactors = FALSE,
                                        colClasses = "character", quote = "",
                                        na.strings = "NA"))
base <- read.delim("dev/flat-corpus/data/baseline-088.tsv", stringsAsFactors = FALSE)
N <- rd("dev/flat-out/accept2/*.tsv")
O <- rd("dev/flat-out/accept/*.tsv")
cat("rows new", nrow(N), "old", nrow(O), " cases new", length(unique(N$id)), "\n")
cat("lib line of a new log:", readLines(Sys.glob("dev/flat-out/accept2-log/*.log")[1], 1), "\n")
O <- O[, c("id", "k", "status", "own_run", "own_ratio", "own_flat", "own_pars")]
names(O)[3:7] <- paste0("old_", names(O)[3:7])
N$k <- n(N$k); O$k <- n(O$k)
M <- merge(N, O, by = c("id", "k"))
M <- merge(M, base[, c("id", "kind", "k", "outcome", "warned")], by = c("id", "kind", "k"))
cat("joined", nrow(M), " check errors:", sum(!is.na(M$own_err)), "\n")
F <- M[M$status == "fit" & M$old_status == "fit", ]
wrong <- F$kind == "DEFECT" & grepl("^SHORT|^SE-WRONG", F$outcome)
silent <- wrong & F$warned == "FALSE"
right <- F$kind == "DEFECT" & grepl("^CORRECT-(QUIET|WARNED)", F$outcome)
ctl <- F$kind == "CONTROL"
coh <- ifelse(silent, "silent", ifelse(wrong, "wrong-warned", ifelse(right, "right",
              ifelse(ctl, "control", ifelse(F$kind == "NOREPRO", "norepro", "other-defect")))))
own <- F$own_flat %in% "TRUE"
old <- F$old_own_flat %in% "TRUE"
cnt <- function(x, m) sprintf("%d/%d", sum(x[m]), sum(m))
cat("\n== Acceptance on the new build\n")
cat("cohorts: wrong", sum(wrong), "silent", sum(silent), "right", sum(right), "control", sum(ctl), "\n")
cat(sprintf("new  silent %s cases %d  right %s  control %s  wrong %s\n", cnt(own, silent),
            length(unique(F$id[silent & own])), cnt(own, right), cnt(own, ctl), cnt(own, wrong)))
cat(sprintf("old  silent %s cases %d  right %s  control %s  wrong %s\n", cnt(old, silent),
            length(unique(F$id[silent & old])), cnt(old, right), cnt(old, ctl), cnt(old, wrong)))
cat("silent cases flagged:", paste(sort(unique(F$id[silent & own])), collapse = ", "), "\n")
cat("verdict new vs old, draw by draw:\n")
print(table(new = own, old = old))
cat("\n== Moved to run = FALSE by the asymmetry bound (old run TRUE, new run FALSE)\n")
mv <- F$old_own_run == "TRUE" & F$own_run == "FALSE"
cat("draws moved:", sum(mv), " of which old-flagged:", sum(mv & old), "\n")
print(table(cohort = coh[mv]))
cat("by case (old ratio range):\n")
for (cid in sort(unique(F$id[mv]))) {
  x <- mv & F$id == cid
  r <- n(F$old_own_ratio[x])
  cat(sprintf("  %-26s %-13s draws %2d of %2d  old ratio [%.3g, %.3g]  asym [%.3g, %.3g]\n", cid,
              coh[x][1], sum(x), sum(F$id == cid), min(r), max(r),
              min(n(F$own_asym[x]), na.rm = TRUE), max(n(F$own_asym[x]), na.rm = TRUE)))
}
cat("other run changes: old FALSE new TRUE", sum(F$old_own_run == "FALSE" & F$own_run == "TRUE"), "\n")
cat("ratios on draws run both times: identical", sum(F$own_ratio == F$old_own_ratio &
                                                    F$own_run == "TRUE" & F$old_own_run == "TRUE"),
    "of", sum(F$own_run == "TRUE" & F$old_own_run == "TRUE"), "\n")
cat("-Inf: old", sum(F$old_own_ratio == "-Inf", na.rm = TRUE), " new", sum(F$own_ratio == "-Inf", na.rm = TRUE), "\n")
cat("\n== Asymmetry\n")
a <- n(F$own_asym)
cat("flagged draws: max asym", signif(max(a[own], na.rm = TRUE), 3), " (case",
    F$id[own][which.max(a[own])], ")\n")
cat("draws by asym band and source:\n")
band <- cut(a, c(-Inf, 1e-9, 1e-6, 1e-3, Inf), right = FALSE)
print(table(band = addNA(band), source = F$own_source))
cat("smallest asym above 1e-3:", signif(min(a[a > 1e-3], na.rm = TRUE), 3), "\n")
cat("largest asym at or below 1e-3:", signif(max(a[a <= 1e-3], na.rm = TRUE), 3), " (",
    F$id[which(a == max(a[a <= 1e-3], na.rm = TRUE))[1]], ")\n")
cat("\n== pars on flagged draws\n")
print(table(paste(F$id[own], F$own_pars[own])))
cat("pars changed from old on flagged draws:", sum(own & old & F$own_pars != F$old_own_pars), "\n")
cat("loading margin: min named", signif(min(n(F$own_load_in[own]), na.rm = TRUE), 3),
    " max not named", signif(max(n(F$own_load_out[own]), na.rm = TRUE), 3), "\n")
cat("JOIN2 DONE\n")
