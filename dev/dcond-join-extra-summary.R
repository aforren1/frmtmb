# Lane dcond (design round d089), phase 1b punch round 1: the tables of
# dev/dcond-join-extra.sh (dev/dcond-out/join-extra/*.tsv) and the
# corpus baseline's outcome counts over 20 draws for the redundancy
# counter-examples. Prints marked blocks for dev/dcond-report.R.
#   draws     pkg mode, draws 0 to 4 of the 7 ulp-unstable defect cases:
#             0.88.0 (the baseline's draw k, and this rerun's scoring of
#             its own 0.88.0 fit), pkg_B and pkg_SE
#   ablate    autoscale off (noauto) on n-slope-neg-reml and
#             d-alias-slope-cor, the optimizer basis off (nobasis) on
#             d-slope-facyear, draws 0 to 4: the fit's outcome and gap
#   minority  the counter-examples' 0.88.0 outcomes over the baseline's
#             20 draws
options(width = 200)
corpus <- "C:/Users/adf44/source/r/frmtmb-wt-dcorpus/dev/fitcorpus"
rd <- function(p) utils::read.delim(p, sep = "\t", quote = "",
                                    stringsAsFactors = FALSE)
B <- rd(file.path(corpus, "data", "baseline-088.tsv"))
fs <- Sys.glob("dev/dcond-out/join-extra/*.tsv")
L <- lapply(fs, function(f) {
  x <- rd(f)
  x[] <- lapply(x, as.character)
  x
})
allc <- unique(unlist(lapply(L, names)))
X <- do.call(rbind, lapply(L, function(x) {
  for (nm in setdiff(allc, names(x))) x[[nm]] <- NA_character_
  x[, allc]
}))
X$k <- as.integer(X$k)
X$base <- B$outcome[match(paste(X$id, X$k), paste(B$id, B$k))]
jobs <- readLines("dev/dcond-out/join-extra-jobs.txt")
cat("BEGIN extra totals\n")
cat(sprintf("jobs %d, with an output row %d\n", length(jobs), nrow(X)))
cat("END extra totals\n\n")
cls <- function(x) sub("-(QUIET|WARNED|SILENT)$", "", x)
cat("BEGIN draws\n")
P <- X[X$mode == "pkg", ]
P <- P[order(P$id, P$k), ]
print(data.frame(id = P$id, k = P$k, base_088 = P$base,
                 rerun_088 = P$pkg_outcome, pkg_B = P$pkg_B_outcome,
                 pkg_SE = P$pkg_SE_outcome), row.names = FALSE)
cat("per case over draws 0 to 4 (0.88.0 baseline -> arm), CORRECT counts:\n")
for (id in unique(P$id)) {
  x <- P[P$id == id, ]
  cat(sprintf("  %-26s 0.88.0 %d of %d correct | pkg_B %d | pkg_SE %d\n",
              id, sum(cls(x$base) == "CORRECT"), nrow(x),
              sum(cls(x$pkg_B_outcome) == "CORRECT"),
              sum(cls(x$pkg_SE_outcome) == "CORRECT")))
}
cat(sprintf("the rerun's own scoring of 0.88.0 equals the baseline's on %d of %d\n",
            sum(cls(P$pkg_outcome) == cls(P$base), na.rm = TRUE), nrow(P)))
cat("END draws\n\n")
cat("BEGIN ablate\n")
A <- X[X$mode %in% c("noauto", "nobasis"), ]
A <- A[order(A$mode, A$id, A$k), ]
print(data.frame(mode = A$mode, id = A$id, k = A$k, base_088 = A$base,
                 ablated = A$pkg_outcome,
                 gap = signif(as.numeric(A$pkg_gap), 3)), row.names = FALSE)
cat("END ablate\n\n")
cat("BEGIN minority\n")
for (id in c("d-slope-facyear", "n-slope-neg-reml", "d-alias-slope-cor",
             "n-ald-sigma-bound")) {
  o <- B$outcome[B$id == id]
  cat(sprintf("  %-20s %s (draw 0: %s)\n", id,
              paste(names(table(o)), table(o), sep = "=", collapse = " "),
              B$outcome[B$id == id & B$k == 0]))
}
cat("END minority\n")
