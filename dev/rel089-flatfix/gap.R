# rel089 flat fix: kind A in the new read. The fits the before-fix
# function flagged in the 11 files (probe rows out/base/) against the
# same fits on the final build (out/v3/, same order): which reading
# stood (coords), and its ratio; beside the true flags' ratios on the
# corpus (out/accept/, final verdicts).
#   Rscript dev/rel089-flatfix/gap.R > dev/rel089-flatfix/gap.log
rd <- function(f) read.delim(f, stringsAsFactors = FALSE, quote = "", na.strings = "NA")
fs <- setdiff(basename(Sys.glob("dev/rel089-flatfix/out/v3/*.tsv")), "test-cert-flat.R.tsv")
rows <- list()
for (f in fs) {
  b <- rd(file.path("dev/rel089-flatfix/out/base", f))
  v <- rd(file.path("dev/rel089-flatfix/out/v3", f))
  if (nrow(b) != nrow(v) || !identical(b$model, v$model)) {
    cat(f, ": rows do not align (", nrow(b), nrow(v), ")\n")
    next
  }
  i <- which(b$flat %in% TRUE)
  rows[[f]] <- data.frame(file = f, model = substr(v$model[i], 1, 40),
                          base_ratio = b$ratio[i], run = v$run[i],
                          coords = v$coords[i], ratio = v$ratio[i],
                          flat = v$flat[i], recs = substr(v$recs[i], 1, 60))
}
D <- do.call(rbind, rows)
cat("fits the before-fix function flagged in the 11 files:", nrow(D), "\n")
cat("flagged on the final build:", sum(D$flat %in% TRUE), "\n")
cat("by the reading that stood:\n")
print(table(coords = D$coords, run = D$run, useNA = "ifany"))
des <- D[D$coords %in% "design", ]
cat("design reading: ratio range [", signif(min(des$ratio), 3), ",",
    signif(max(des$ratio), 3), "] on", nrow(des), "fits\n")
se <- D[D$coords %in% "se", ]
if (nrow(se)) {
  cat("resolved by the standard-error check (ratio stays the natural one):\n")
  print(se[, c("file", "model", "ratio")], row.names = FALSE)
}
nat <- D[D$coords %in% "natural" & D$run %in% TRUE, ]
cat("natural reading kept, not flat (explained parameters held):", nrow(nat),
    " ratio range [", signif(min(nat$ratio), 3), ",", signif(max(nat$ratio), 3), "]\n")
cat("not run (every parameter explained, or asymmetric):", sum(!(D$run %in% TRUE)), "\n")
A <- do.call(rbind, lapply(Sys.glob("dev/rel089-flatfix/out/accept/*.tsv"), rd))
tf <- A[A$new_flat %in% TRUE, ]
cat("true flags on the corpus (final verdict): ratio range [",
    signif(min(abs(tf$new_ratio)), 3), ",", signif(max(abs(tf$new_ratio)), 3), "] in |ratio| on",
    nrow(tf), "draws of", paste(unique(tf$id), collapse = ", "), "\n")
cat("gap: smallest kind A design ratio / largest true-flag |ratio| =",
    signif(min(des$ratio) / max(abs(tf$new_ratio)), 3), "\n")
cat("GAP DONE\n")
