# Reviewer's own [JOIN] comparison: base R only, no corpus helpers.
.libPaths(c("C:/Users/adf44/source/r/rellib-r31",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
rd <- function(p) {
  utils::read.delim(p, colClasses = "character", na.strings = character(0),
                    quote = "", comment.char = "")
}
setwd("C:/Users/adf44/source/r/frmtmb-wt-olre")
new <- rd("dev/olre-out/join-new/results.tsv")
cat("new rows", nrow(new), " unique id/k", nrow(unique(new[, c("id", "k")])), "\n")
print(table(new$kind, new$k))
cat("CONTROL warned:", sum(new$kind == "CONTROL" & new$warned == "TRUE"),
    "of", sum(new$kind == "CONTROL"), "\n")
cat("CONTROL outcome:\n"); print(table(new$outcome[new$kind == "CONTROL"]))
print(table(new$kind, new$outcome))
# every log names the build's library
logs <- list.files("dev/olre-out/join-new/logs", pattern = "\\.log$",
                   full.names = TRUE)
logs <- logs[basename(logs) != "bind.log"]
hdr <- vapply(logs, function(f) {
  l <- readLines(f, n = 5, warn = FALSE)
  paste(grepl("wt-olre-lib/frmtmb", l[2], fixed = TRUE),
        grepl("RTMB 3.0", l[1], fixed = TRUE))
}, "")
cat("case logs", length(logs), "header (olre lib, RTMB 3.0):\n")
print(table(hdr))
cols <- c("status", "outcome", "warned", "wcls", "policy_wcls", "mcls",
          "se_lost", "err_class")
for (b in c(base3 = "../frmtmb-wt-base3/dev/base3-out/r31/results.tsv",
            startchk = "../frmtmb-wt-startchk/dev/startchk-out/join-base/results.tsv")) {
  old <- rd(b)
  cat("\n== base", b, " frmtmb:", unique(old$frmtmb), "\n")
  key_n <- paste(new$id, new$k)
  key_o <- paste(old$id, old$k)
  cat("dup keys in base:", sum(duplicated(key_o)), "\n")
  j <- match(key_n, key_o)
  cat("in both:", sum(!is.na(j)), "of", nrow(new), "\n")
  for (cc in cols) {
    if (!cc %in% names(old)) { cat(cc, "absent in base\n"); next }
    d <- which(!is.na(j) & new[[cc]] != old[[cc]][j])
    cat(sprintf("%-12s differ: %d\n", cc, length(d)))
    for (i in head(d, 8)) {
      cat("   ", new$id[i], new$k[i], ":", old[[cc]][j[i]], "->", new[[cc]][i], "\n")
    }
  }
  # olre and nlev_1 in any class column, either arm
  for (pat in c("olre", "nlev_1", "single level", "own random effect")) {
    hn <- grepl(pat, paste(new$wcls, new$policy_wcls, new$mcls, new$diag))
    ho <- grepl(pat, paste(old$wcls, old$policy_wcls, old$mcls, old$diag))[j]
    cat(sprintf("pattern %-18s new %d base %d\n", pat, sum(hn), sum(ho, na.rm = TRUE)))
  }
}
