# Reviewer of lane flat, punch verification: recount the lane's
# punch-list rows (dev/flat-out/accept2/, the asymmetry build) against the
# corpus baseline with my own cohort rules (as dev/flat-rev-join.R), the
# 206 draws moved to run = FALSE, and every draw whose asymmetry lies
# between 1e-6 and 1e-3. Also my own draw-0 asymmetry
# (dev/flat-rev-out/asym.tsv, measured before the punch round) against
# the lane's column.
#   Rscript dev/flat-rev-punch.R > dev/flat-rev-punch.log
rd <- function(g) do.call(rbind, lapply(Sys.glob(g), read.delim,
                                        stringsAsFactors = FALSE,
                                        colClasses = "character"))
n <- function(x) suppressWarnings(as.numeric(x))
wt <- "C:/Users/adf44/source/r/frmtmb-wt-flat/dev/"
N <- rd(paste0(wt, "flat-out/accept2/*.tsv"))
O <- rd(paste0(wt, "flat-out/accept/*.tsv"))
B <- read.delim("C:/Users/adf44/source/r/frmtmb-wt-dcorpus/dev/fitcorpus/data/baseline-088.tsv",
                stringsAsFactors = FALSE)
cat("rows new", nrow(N), " old", nrow(O), " cases", length(unique(N$id)), "\n")
N$k <- n(N$k); O$k <- n(O$k)
M <- merge(N, B[, c("id", "kind", "k", "outcome", "warned")],
           by = c("id", "kind", "k"), all.x = TRUE)
M <- merge(M, O[, c("id", "kind", "k", "own_run", "own_ratio", "own_flat",
                    "own_pars")],
           by = c("id", "kind", "k"), suffixes = c("", ".old"), all.x = TRUE)
cat("no baseline:", sum(is.na(M$outcome)), " no old row:",
    sum(is.na(M$own_run.old)), "\n")
F <- M[M$status == "fit", ]
wrong <- F$kind == "DEFECT" & grepl("^SHORT|^SE-WRONG", F$outcome)
silent <- wrong & F$warned == "FALSE"
right <- F$kind == "DEFECT" & grepl("^CORRECT-(QUIET|WARNED)", F$outcome)
ctl <- F$kind == "CONTROL"
coh <- ifelse(silent, "silent", ifelse(wrong, "wrong-warned",
              ifelse(right, "right", ifelse(ctl, "control",
                     tolower(F$kind)))))
fl <- F$own_flat == "TRUE"
cat("fit draws", nrow(F), "\n")
cat(sprintf("new: silent %d/%d cases %d  right %d/%d  control %d/%d  wrong %d/%d\n",
            sum(fl[silent]), sum(silent), length(unique(F$id[silent & fl])),
            sum(fl[right]), sum(right), sum(fl[ctl]), sum(ctl),
            sum(fl[wrong]), sum(wrong)))
cat("verdict new vs old:\n")
print(table(new = fl, old = F$own_flat.old == "TRUE"))
mv <- F$own_run.old == "TRUE" & F$own_run == "FALSE"
cat("\nmoved to run = FALSE:", sum(mv), " old-flagged among them:",
    sum(mv & F$own_flat.old == "TRUE"), "\n")
print(table(coh[mv]))
cat("by case:\n")
print(table(F$id[mv], coh[mv]))
cat("old ratio of the moved draws: -Inf", sum(F$own_ratio.old[mv] == "-Inf"),
    " max finite", max(n(F$own_ratio.old[mv]), na.rm = TRUE), "\n")
cat("other run changes (old FALSE, new TRUE):",
    sum(F$own_run.old == "FALSE" & F$own_run == "TRUE"), "\n")
both <- F$own_run.old == "TRUE" & F$own_run == "TRUE"
cat("ratio identical on draws run both times:",
    sum(F$own_ratio[both] == F$own_ratio.old[both]), "of", sum(both), "\n")
cat("pars changed on flagged draws:", sum(fl & F$own_pars != F$own_pars.old),
    " cases:", paste(unique(F$id[fl & F$own_pars != F$own_pars.old]),
                     collapse = ", "), "\n")

a <- n(F$own_asym)
cat("\n== asymmetry bands by cohort and flag\n")
band <- cut(a, c(-Inf, 1e-9, 1e-6, 1e-4, 1e-3, Inf), right = FALSE)
print(table(band, coh, useNA = "ifany"))
cat("flagged by band:\n")
print(table(band[fl], coh[fl], useNA = "ifany"))
mid <- !is.na(a) & a >= 1e-6 & a <= 1e-3
cat("\ndraws with 1e-6 <= asym <= 1e-3:", sum(mid), "\n")
agg <- aggregate(cbind(asym = a[mid], ratio = n(F$own_ratio[mid])),
                 list(id = F$id[mid], cohort = coh[mid],
                      flat = F$own_flat[mid]),
                 function(x) paste(signif(range(x), 3), collapse = " to "))
agg$draws <- as.vector(table(paste(F$id[mid], coh[mid], F$own_flat[mid]))[
  paste(agg$id, agg$cohort, agg$flat)])
print(agg, row.names = FALSE)
cat("smallest |ratio| among mid-band draws that are not flagged:",
    signif(min(abs(n(F$own_ratio[mid & !fl])), na.rm = TRUE), 3), "\n")
cat("largest asym <= 1e-3:", signif(max(a[!is.na(a) & a <= 1e-3]), 3),
    " at", F$id[which(a == max(a[!is.na(a) & a <= 1e-3]))[1]],
    "; smallest > 1e-3:", signif(min(a[!is.na(a) & a > 1e-3]), 3), " at",
    F$id[which(a == min(a[!is.na(a) & a > 1e-3]))[1]], "\n")
cat("\n== d-gau1e5-sdzero per draw\n")
g <- F[F$id == "d-gau1e5-sdzero", c("k", "outcome", "own_run", "own_ratio",
                                     "own_asym", "own_ratio.old")]
print(g[order(g$k), ], row.names = FALSE)
cat("\n== my draw-0 asymmetry (before the punch) vs the lane's column\n")
A <- read.delim(paste0(wt, "flat-rev-out/asym.tsv"), stringsAsFactors = FALSE)
J <- merge(A, F[F$k == 0, c("id", "own_asym")], by = "id")
r <- n(J$own_asym) / J$asym
ok <- is.finite(r)
cat("draw-0 RE fits joined", nrow(J), " both finite", sum(ok),
    " |log10(lane/mine)| max", signif(max(abs(log10(r[ok]))), 3),
    " median", signif(median(abs(log10(r[ok]))), 3), "\n")
far <- J[ok & abs(log10(r)) > 0.3, c("id", "asym", "own_asym")]
if (nrow(far)) print(far, row.names = FALSE)
cat("same side of 1e-3:", sum((J$asym > 1e-3) == (n(J$own_asym) > 1e-3),
                              na.rm = TRUE), "of", sum(ok), "\n")
cat("PUNCH REV DONE\n")
