# rel089 flat fix: rows of out/acceptH/ where the waiting SE check ran
# first (new_se_first), by kind, and the flat test's seconds there.
P <- do.call(rbind, lapply(Sys.glob("dev/rel089-flatfix/out/acceptH/*.tsv"), function(f)
  read.delim(f, colClasses = "character", quote = "")[, c("id", "kind", "k", "status", "fit_sec", "level", "new_flat", "new_sec", "new_se_first")]))
F <- P[P$status == "fit", ]
cat("fitted rows", nrow(F), " se_first TRUE by kind:\n"); print(table(F$kind, F$new_se_first))
S <- F[F$new_se_first == "TRUE", ]
if (nrow(S)) {
  S$ratio <- as.numeric(S$new_sec) / as.numeric(S$fit_sec)
  print(S[, c("id", "k", "level", "new_flat", "fit_sec", "new_sec", "ratio")], row.names = FALSE)
}
