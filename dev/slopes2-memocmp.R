# Lane slopes2: dev/slopes2-memo.R's values, lib against base.
b <- readRDS("dev/slopes2-log/memo-base.rds"); l <- readRDS("dev/slopes2-log/memo-lib.rds")
for (k in names(b)) for (v in names(b[[k]])) {
  x <- as.matrix(b[[k]][[v]]); y <- as.matrix(l[[k]][[v]])
  cat(sprintf("groups %s %-3s identical %-5s max relative difference %.2e\n", k, v,
              identical(unname(x), unname(y)), max(abs(y - x) / pmax(abs(x), 1e-300))))
}
