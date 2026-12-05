# Lane gpby (round of 2026-12-03), item 2: summary of the scope grid of
# dev/gpby-r87-scope.R on both arms. Per class: rows; per arm, rows short
# of best = max(lane and ref of both arms) by more than 1e-3, and of those
# the silent ones (code 0, no warning), with the worst gap; rows whose
# lane value moved between arms by more than 1e-6 (up or down), rows whose
# warnings or code changed, the control (ref equal on both arms), and the
# wall time of the default fits, after over before.
#   Rscript dev/gpby-r87-scopesum.R <before.log> <after.log>
a <- commandArgs(TRUE)
rd <- function(f) {
  l <- grep("^SCOPE ", readLines(f), value = TRUE)
  l <- l[!grepl(" ERROR ", l)]
  p <- regmatches(l, regexec(paste0(
    "^SCOPE (\\S+) (\\S+) (\\d+) (\\d+) \\| lane (\\S+) conv (\\d+) ",
    "w \\[([^]]*)\\] \\| ref (\\S+) \\| wall (\\S+)"), l))
  d <- do.call(rbind, lapply(p, function(m) {
    data.frame(cl = m[2], key = paste(m[3], m[4], m[5]),
               lane = as.numeric(m[6]), conv = as.integer(m[7]),
               w = m[8], ref = as.numeric(m[9]), wall = as.numeric(m[10]))
  }))
  d$id <- paste(d$cl, d$key)
  d
}
b <- rd(a[1])
f <- rd(a[2])
m <- merge(b, f, by = c("id", "cl", "key"), suffixes = c(".b", ".a"))
cat("rows before", nrow(b), "after", nrow(f), "joined", nrow(m), "\n")
best <- pmax(m$lane.b, m$lane.a, m$ref.b, m$ref.a)
for (cl in unique(m$cl)) {
  i <- m$cl == cl
  sb <- i & m$lane.b < best - 1e-3
  sa <- i & m$lane.a < best - 1e-3
  silb <- sb & m$conv.b == 0 & !nzchar(m$w.b)
  sila <- sa & m$conv.a == 0 & !nzchar(m$w.a)
  wb <- if (any(sb)) max(best[sb] - m$lane.b[sb]) else 0
  wa <- if (any(sa)) max(best[sa] - m$lane.a[sa]) else 0
  up <- i & m$lane.a > m$lane.b + 1e-6
  dn <- i & m$lane.a < m$lane.b - 1e-6
  wch <- i & (m$w.a != m$w.b | m$conv.a != m$conv.b)
  ctl <- sum(i & m$ref.a == m$ref.b)
  cat(sprintf(paste("SUM %-4s rows %d | before short %d silent %d worst %.3f",
                    "| after short %d silent %d worst %.3f | moved up %d down %d",
                    "| warn/code changed %d | ref equal %d of %d",
                    "| wall after/before %.3f (%.1f / %.1f s)\n"),
              cl, sum(i), sum(sb), sum(silb), wb, sum(sa), sum(sila), wa,
              sum(up), sum(dn), sum(wch), ctl, sum(i),
              sum(m$wall.a[i]) / sum(m$wall.b[i]), sum(m$wall.a[i]),
              sum(m$wall.b[i])))
  for (j in which(up | dn | wch | sa)) {
    cat(sprintf("  ROW %s | before %.6f conv %d [%s] | after %.6f conv %d [%s] | best %.6f\n",
                m$id[j], m$lane.b[j], m$conv.b[j], m$w.b[j], m$lane.a[j],
                m$conv.a[j], m$w.a[j], best[j]))
  }
}
