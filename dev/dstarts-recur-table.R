# Lane dstarts, punch round 1: the recursion table of the record, read
# from the reviewer's trace() runs (dev/dstarts-rev-recur.R and
# dev/dstarts-rev-recur2.R, logs of the same names). Each case block is
# "== label (t s) logLik v" followed by named counts printed by print().
# Run: Rscript dev/dstarts-recur-table.R
get_blocks <- function(f) {
  L <- readLines(f, warn = FALSE)
  h <- grep("^== ", L)
  lapply(seq_along(h), function(i) {
    e <- if (i < length(h)) h[i + 1] - 1 else length(L)
    body <- L[(h[i] + 1):e]
    body <- body[!grepl("^done|^\\s*$|^Untracing", body)]
    cnt <- integer(0)
    for (j in seq(1, length(body) - 1, by = 2)) {
      nm <- strsplit(trimws(body[j]), "\\s+")[[1]]
      v <- suppressWarnings(as.integer(strsplit(trimws(body[j + 1]), "\\s+")[[1]]))
      if (length(nm) == length(v) && !anyNA(v)) cnt[nm] <- v
    }
    list(label = sub("^== (.*?)  [(].*$", "\\1", L[h[i]]), cnt = cnt)
  })
}
b <- c(get_blocks("dev/dstarts-rev-recur.log"),
       get_blocks("dev/dstarts-rev-recur2.log"))
g <- function(x, k) if (is.na(x[k])) 0L else x[[k]]
cat("| fit (reviewer's run) | fit_assembled() calls | max depth | nlminb runs | autoscale pre-fits | autoscale choices |\n")
cat("|---|---|---|---|---|---|\n")
for (x in b)
  cat(sprintf("| %s | %d | %d | %d | %d | %d |\n", gsub("[|]", "\\\\|", x$label),
              g(x$cnt, "fit_assembled"), g(x$cnt, "fa_maxdepth"),
              g(x$cnt, "nlminb"), g(x$cnt, "autoscale_prefit"),
              g(x$cnt, "autoscale_choose")))
