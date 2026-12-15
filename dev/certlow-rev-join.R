# Reviewer: recompute the item-6 [JOIN] counts from the three results.tsv
rd <- function(d) {
  x <- read.delim(file.path("dev", d, "results.tsv"), stringsAsFactors = FALSE,
                  na.strings = c("NA", ""), quote = "")
  x$key <- paste(x$id, x$k)
  x
}
b <- rd("certlow-join-before"); a <- rd("certlow-join-after"); a6 <- rd("certlow-join-after6")
cat("rows", nrow(b), nrow(a), nrow(a6), " kinds:", table(a6$kind), "\n")
stopifnot(setequal(a$key, a6$key), setequal(b$key, a6$key))
m <- merge(a[, c("key", "id", "kind", "outcome", "wcls")], a6[, c("key", "outcome", "wcls", "se_lost", "se_lost_wrong")], by = "key", suffixes = c(".a", ".a6"))
ch <- m[m$wcls.a %in% NA != m$wcls.a6 %in% NA | (!is.na(m$wcls.a) & !is.na(m$wcls.a6) & m$wcls.a != m$wcls.a6), ]
cat("warning-class changes after -> after6:", nrow(ch), " cases:", length(unique(ch$id)), "\n")
print(table(paste(ch$wcls.a, "->", ch$wcls.a6)))
print(table(ch$id, ch$kind))
cat("outcome changes after -> after6:", sum(m$outcome.a != m$outcome.a6), "\n")
print(table(ch$outcome.a6))
w <- function(x) !is.na(x$warned) & x$warned %in% c(TRUE, "TRUE")
for (nm in c("b", "a", "a6")) {
  x <- get(nm)
  cat(nm, "controls:", sum(x$kind == "CONTROL"), "warned:", sum(x$kind == "CONTROL" & w(x)), "\n")
}
cat("CONTROL with wcls containing undetermined (a6):", sum(a6$kind == "CONTROL" & grepl("undetermined", a6$wcls)), "\n")
mb <- merge(b[, c("key", "outcome", "wcls")], a6[, c("key", "outcome", "wcls")], by = "key", suffixes = c(".b", ".a6"))
cat("before -> after6 outcome changes:", sum(mb$outcome.b != mb$outcome.a6), "\n")
print(table(paste(mb$outcome.b, "->", mb$outcome.a6)[mb$outcome.b != mb$outcome.a6]))
cat("before -> after6 wcls changes:", sum(mb$wcls.b %in% NA != mb$wcls.a6 %in% NA | (!is.na(mb$wcls.b) & !is.na(mb$wcls.a6) & mb$wcls.b != mb$wcls.a6)), "\n")
print(ch[, c("key", "outcome.a6", "se_lost", "se_lost_wrong")], row.names = FALSE)
