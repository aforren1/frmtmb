# Lane gpby, fix round 1: summary of dev/gpby-r87-mgrid.R on the union grid.
# best = max(reference, every arm; for the lane set also the reference of
# dev/gpby-r87-scope.R). Per class and arm: rows short of best by more
# than 1e-3 (silent: code 0, no warning) and the worst gap; against off
# (the base's start): rows moved up and down by more than 1e-3, rows whose
# warnings or code changed (all, then those that did not move up), rows
# that went from a warning to none without moving up; wall, arm over off.
# Also checks off against the base build's own logs where they exist.
#   Rscript dev/gpby-r87-mgsum.R <mgrid logs...>
fs <- commandArgs(TRUE)
`%||%` <- function(a, b) if (is.null(a)) b else a
l <- unlist(lapply(fs, function(f) grep("^MG (rv|lane) ", readLines(f),
                                         value = TRUE)))
arms <- c("off", "m1", "m3", "m11")
rows <- lapply(l, function(s) {
  p <- strsplit(s, " \\| ")[[1]]
  h <- strsplit(p[1], " ")[[1]]
  out <- list(set = h[2], cl = h[3], key = paste(h[4:6], collapse = " "),
              ref = as.numeric(sub("^ref ", "", p[length(p)])))
  for (a in arms) {
    q <- p[grepl(paste0("^", a, " "), p)]
    m <- regmatches(q, regexec(paste0("^", a,
      " (\\S+) c(\\d+) \\[([^]]*)\\] (\\S+)$"), q))[[1]]
    if (length(m)) {
      out[[a]] <- list(ll = as.numeric(m[2]), cv = as.integer(m[3]),
                       w = m[4], el = as.numeric(m[5]))
    } else out[[a]] <- list(ll = NA_real_, cv = NA_integer_, w = "ERR",
                            el = NA_real_)
  }
  out
})
# the lane set's references from the scope grid (best of 10 theta starts)
sref <- list()
for (f in c("C:/Users/adf44/source/r/frmtmb-wt-gpby/dev/gpby-r87-out/scope-g1-before.log",
            "C:/Users/adf44/source/r/frmtmb-wt-gpby/dev/gpby-r87-out/scope-g1-after.log")) {
  for (s in grep("^SCOPE ", readLines(f), value = TRUE)) {
    m <- regmatches(s, regexec(
      "^SCOPE (\\S+) (\\S+ \\d+ \\d+) .* \\| ref (\\S+) ", s))[[1]]
    if (length(m)) sref[[paste(m[2], m[3])]] <- max(as.numeric(m[4]),
      sref[[paste(m[2], m[3])]] %||% -Inf)
  }
}
# the base build's own values: the reviewer's before logs and the scope's
base <- list()
for (f in c("C:/Users/adf44/source/r/frmtmb-wt-gpby/dev/reviews/gpby-rv-out/grid-g1-before.log",
            "C:/Users/adf44/source/r/frmtmb-wt-gpby/dev/reviews/gpby-rv-out/grid-g2-before.log")) {
  for (s in grep("^GRID .*\\| ll ", readLines(f), value = TRUE)) {
    m <- regmatches(s, regexec("^GRID (\\S+) (\\S+ \\d+ \\d+) \\| ll (\\S+)",
                               s))[[1]]
    base[[paste("rv", m[2], m[3])]] <- as.numeric(m[4])
  }
}
for (s in grep("^SCOPE ", readLines("C:/Users/adf44/source/r/frmtmb-wt-gpby/dev/gpby-r87-out/scope-g1-before.log"),
               value = TRUE)) {
  m <- regmatches(s, regexec("^SCOPE (\\S+) (\\S+ \\d+ \\d+) \\| lane (\\S+)",
                             s))[[1]]
  if (length(m)) base[[paste("lane", m[2], m[3])]] <- as.numeric(m[4])
}
nb <- 0L; neq <- 0L; bad <- character()
for (r in rows) {
  b <- base[[paste(r$set, r$cl, r$key)]]
  if (!is.null(b) && !is.na(r$off$ll)) {
    nb <- nb + 1L
    if (abs(b - r$off$ll) <= 1e-6) neq <- neq + 1L else
      bad <- c(bad, sprintf("%s %s %s base %.6f off %.6f", r$set, r$cl,
                            r$key, b, r$off$ll))
  }
}
cat(sprintf("BASECHECK off equals the base build's own log on %d of %d rows\n",
            neq, nb))
for (b in bad) cat("  BASEDIFF", b, "\n")
best <- vapply(rows, function(r) {
  v <- c(r$ref, vapply(arms, function(a) r[[a]]$ll, 0))
  if (r$set == "lane") v <- c(v, sref[[paste(r$cl, r$key)]] %||% NA)
  max(v, na.rm = TRUE)
}, 0)
cls <- vapply(rows, function(r) paste(r$set, r$cl, sep = ":"), "")
summ <- function(idx, label) {
  for (a in arms) {
    ll <- vapply(rows[idx], function(r) r[[a]]$ll, 0)
    off <- vapply(rows[idx], function(r) r$off$ll, 0)
    cv <- vapply(rows[idx], function(r) r[[a]]$cv, 0L)
    w <- vapply(rows[idx], function(r) r[[a]]$w, "")
    cv0 <- vapply(rows[idx], function(r) r$off$cv, 0L)
    w0 <- vapply(rows[idx], function(r) r$off$w, "")
    el <- vapply(rows[idx], function(r) r[[a]]$el, 0)
    el0 <- vapply(rows[idx], function(r) r$off$el, 0)
    bb <- best[idx]
    sh <- !is.na(ll) & ll < bb - 1e-3
    sil <- sh & cv == 0L & !nzchar(w)
    up <- !is.na(ll) & ll > off + 1e-3
    dn <- !is.na(ll) & ll < off - 1e-3
    wc <- !is.na(ll) & (w != w0 | cv != cv0)
    lost <- !up & nzchar(w0) & !nzchar(w)
    cat(sprintf(paste("SUM %-12s %-3s rows %3d | short %3d silent %3d worst %7.3f",
                      "| up %3d down %2d | warn/code changed %3d (not up %2d)",
                      "| warned->none not up %d | wall %.1f ratio %.3f\n"),
                label, a, length(idx), sum(sh), sum(sil),
                if (any(sh)) max(bb[sh] - ll[sh]) else 0, sum(up), sum(dn),
                sum(wc), sum(wc & !up), sum(lost), sum(el, na.rm = TRUE),
                sum(el, na.rm = TRUE) / sum(el0, na.rm = TRUE)))
  }
}
for (c in sort(unique(cls))) summ(which(cls == c), c)
summ(seq_along(rows), "ALL")
# the rows that move down, change warnings without moving up, or stay
# silently short by more than 1 on the chosen arms
for (j in seq_along(rows)) {
  r <- rows[[j]]
  f <- function(a) sprintf("%s %.6f c%d [%s]", a, r[[a]]$ll, r[[a]]$cv,
                           r[[a]]$w)
  flag <- any(vapply(arms[-1], function(a) {
    x <- r[[a]]
    !is.na(x$ll) && (x$ll < r$off$ll - 1e-3 ||
      ((x$w != r$off$w || x$cv != r$off$cv) && !(x$ll > r$off$ll + 1e-3)) ||
      (x$ll < best[j] - 1 && x$cv == 0L && !nzchar(x$w)))
  }, NA))
  if (flag) cat(sprintf("ROW %s %s %s | %s | best %.6f\n", r$set, r$cl, r$key,
                        paste(vapply(arms, f, ""), collapse = " | "),
                        best[j]))
}
# silent short fits by size, per arm (for the help page's caveat)
for (a in arms) {
  ll <- vapply(rows, function(r) r[[a]]$ll, 0)
  sil <- vapply(rows, function(r) r[[a]]$cv == 0L && !nzchar(r[[a]]$w), NA)
  gap <- best - ll
  cat(sprintf("SILENT %-3s | > 1: %d | > 5: %d | > 10: %d | > 20: %d | worst %.3f\n",
              a, sum(sil & gap > 1, na.rm = TRUE), sum(sil & gap > 5, na.rm = TRUE),
              sum(sil & gap > 10, na.rm = TRUE), sum(sil & gap > 20, na.rm = TRUE),
              max(ifelse(sil, gap, 0), na.rm = TRUE)))
}
# the fits silently short at m = 3, worst first
a <- "m3"
ll <- vapply(rows, function(r) r[[a]]$ll, 0)
sil <- vapply(rows, function(r) r[[a]]$cv == 0L && !nzchar(r[[a]]$w), NA)
gap <- best - ll
o <- order(-gap)
o <- o[sil[o] & gap[o] > 1e-3]
for (j in o) {
  r <- rows[[j]]
  cat(sprintf("SHORTM3 %s %s %s | m3 %.6f | best %.6f | gap %.3f | off %.6f\n",
              r$set, r$cl, r$key, ll[j], best[j], gap[j], r$off$ll))
}
