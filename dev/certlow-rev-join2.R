# Reviewer (re-review): recount the [JOIN] deltas of the FIX-round build
# (certlow-join-fix5) against 0.89.1 (certlow-join-before) and the item-6
# build (certlow-join-after6). Usage: Rscript dev/certlow-rev-join2.R
rd <- function(d) {
  x <- read.delim(file.path("dev", d, "results.tsv"), stringsAsFactors = FALSE,
                  na.strings = c("NA", ""), quote = "")
  x$key <- paste(x$id, x$k)
  x
}
b <- rd("certlow-join-before"); a6 <- rd("certlow-join-after6"); f5 <- rd("certlow-join-fix5")
cat("rows", nrow(b), nrow(a6), nrow(f5), "\n"); print(table(f5$kind))
stopifnot(setequal(b$key, f5$key), setequal(a6$key, f5$key))
cmp <- function(x, y, lx, ly) {
  m <- merge(x[, c("key", "id", "kind", "outcome", "wcls")],
             y[, c("key", "outcome", "wcls", "frmtmb")], by = "key", suffixes = c(".x", ".y"))
  wx <- ifelse(is.na(m$wcls.x), "", m$wcls.x); wy <- ifelse(is.na(m$wcls.y), "", m$wcls.y)
  ch <- m[wx != wy, ]
  cat("\n==", lx, "->", ly, ": wcls changes", nrow(ch), "draws in", length(unique(ch$id)), "cases; outcome changes",
      sum(m$outcome.x != m$outcome.y), "\n")
  print(table(ch$kind))
  tx <- function(s) sub("frmtmb_cert_", "", s)
  print(table(paste(tx(wx[wx != wy]), "->", tx(wy[wx != wy]))))
  print(table(ch$id, ch$outcome.y))
  invisible(ch)
}
cmp(b, f5, "0.89.1", "fix5")
cmp(a6, f5, "after6", "fix5")
w <- function(x) x$kind == "CONTROL" & !is.na(x$wcls) & nzchar(x$wcls)
cat("\ncontrols with a warning class: before", sum(w(b)), "after6", sum(w(a6)), "fix5", sum(w(f5)), "\n")
cat("fix5 build version column:", unique(f5$frmtmb), " before:", unique(b$frmtmb), "\n")
