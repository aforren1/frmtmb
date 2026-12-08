# Lane gpjoint: dev/reviews/gpjoint-rv-hscmp.R reading dev/gpjoint-out/rv/ (the
# review's hs-base.log, the lane's rerun hs-lane.log).
# Reviewer of lane gpjoint: gpjoint-rv-hs.R's two arms per row against
# the lane log's reference (best of theta starts and both arms).
rd <- function(f) {
  out <- list()
  for (l in grep("^GRID hs .* \\| ll ", readLines(f), value = TRUE)) {
    p <- strsplit(l, " \\| ")[[1]]
    key <- sub("^GRID hs ", "", p[1])
    q <- regmatches(p[2], regexec("ll (\\S+) c(\\d+) \\[(.*)\\] (\\S+)", p[2]))[[1]]
    out[[key]] <- list(ll = as.numeric(q[2]), code = as.integer(q[3]),
                       warn = q[4], el = as.numeric(q[5]))
  }
  out
}
R <- "dev/gpjoint-out/rv"
b <- rd(file.path(R, "hs-base.log")); l <- rd(file.path(R, "hs-lane.log"))
refs <- list()
for (x in grep("^REF hs ", readLines(file.path(R, "hs-lane.log")), value = TRUE)) {
  p <- strsplit(x, " +")[[1]]
  refs[[paste(p[3:6], collapse = " ")]] <- as.numeric(p[9])
}
keys <- intersect(names(b), names(l))
tab <- do.call(rbind, lapply(keys, function(k) {
  best <- max(b[[k]]$ll, l[[k]]$ll, refs[[k]] %||% -Inf)
  sil <- function(x) best - x$ll > 1e-3 && x$code == 0 && !nzchar(x$warn)
  data.frame(key = k, cls = strsplit(k, " ")[[1]][1], d = l[[k]]$ll - b[[k]]$ll,
             bsil = sil(b[[k]]), lsil = sil(l[[k]]),
             bgap = best - b[[k]]$ll, lgap = best - l[[k]]$ll,
             chg = b[[k]]$code != l[[k]]$code || b[[k]]$warn != l[[k]]$warn,
             bel = b[[k]]$el, lel = l[[k]]$el,
             bw = sprintf("c%d[%s]", b[[k]]$code, b[[k]]$warn),
             lw = sprintf("c%d[%s]", l[[k]]$code, l[[k]]$warn))
}))
for (cl in c(unique(tab$cls), "ALL")) {
  u <- if (cl == "ALL") tab else tab[tab$cls == cl, ]
  cat(sprintf("HSCMP %-8s rows %3d | silent short base %2d (worst %6.3f) lane %2d (worst %6.3f) | up %2d down %2d | warn/code changed %2d | wall ratio %.3f\n",
              cl, nrow(u), sum(u$bsil), max(c(0, u$bgap[u$bsil])), sum(u$lsil),
              max(c(0, u$lgap[u$lsil])), sum(u$d > 1e-3), sum(u$d < -1e-3),
              sum(u$chg), sum(u$lel) / sum(u$bel)))
}
for (i in which(tab$d < -1e-3 | (tab$chg & !(tab$d > 1e-3)))) with(tab[i, ],
  cat(sprintf("HSROW %s | d %.4f | base %s gap %.3f | lane %s gap %.3f\n", key, d, bw, bgap, lw, lgap)))
for (i in which(tab$lsil)) with(tab[i, ],
  cat(sprintf("HSLSIL %s | lane gap %.3f | base %s gap %.3f\n", key, lgap, bw, bgap)))
