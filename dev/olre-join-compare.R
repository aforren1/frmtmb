# The lane's [JOIN] rows (dev/olre-out/join-new) against rellib-r31's rows
# of the same draws, draw by draw: outcome, warned and the warning
# classes. Base: lane base3's baseline run of 0.89.1 on rellib-r31
# (read-only), and lane startchk's join-base where it holds the draw.
#   Rscript dev/olre-join-compare.R
source("dev/olre-corpus/lib.R")
new <- fc_read_tsv("dev/olre-out/join-new/results.tsv")
bases <- c(base3 = "../frmtmb-wt-base3/dev/base3-out/r31/results.tsv",
           startchk = "../frmtmb-wt-startchk/dev/startchk-out/join-base/results.tsv")
cat("new rows:", nrow(new), "| controls warned:",
    sum(new$kind == "CONTROL" & new$warned %in% c(TRUE, "TRUE")), "of",
    sum(new$kind == "CONTROL"), "\n")
cat("new outcomes by kind:\n")
print(table(new$kind, new$outcome))
for (b in names(bases)) {
  if (!file.exists(bases[[b]])) { cat("\nbase", b, "absent\n"); next }
  old <- fc_read_tsv(bases[[b]])
  cat("\n== against", b, ":", bases[[b]], "\n")
  cat("frmtmb in base:", paste(unique(old$frmtmb), collapse = ","), "\n")
  m <- merge(new[, c("id", "kind", "k", "outcome", "warned", "wcls")],
             old[, c("id", "k", "outcome", "warned", "wcls")],
             by = c("id", "k"), suffixes = c(".new", ".old"))
  cat("draws in both:", nrow(m), "of", nrow(new), "\n")
  na <- function(x) ifelse(is.na(x), "", as.character(x))
  dif <- m[m$outcome.new != m$outcome.old | na(m$warned.new) != na(m$warned.old) |
             na(m$wcls.new) != na(m$wcls.old), ]
  cat("draws that differ (outcome, warned or classes):", nrow(dif), "\n")
  if (nrow(dif)) {
    for (i in seq_len(nrow(dif))) {
      r <- dif[i, ]
      cat(sprintf("  %s k=%s %s: %s/%s/%s -> %s/%s/%s\n", r$id, r$k, r$kind,
                  r$outcome.old, r$warned.old, na(r$wcls.old),
                  r$outcome.new, r$warned.new, na(r$wcls.new)))
    }
  }
}
cat("OLRE JOIN COMPARE DONE\n")
