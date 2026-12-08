# Lane gpjoint: summary of the 660-row grid. Reads the base arm's GRID and
# REF lines (dev/gpjoint-out/grid-base-*.log), and any further arms from
# GRID logs (dev/gpjoint-grid.R, arm named by the file's ARM line) or TRY
# logs (dev/gpjoint-try.R, arms inside each line). best = the highest of
# the reference and every arm; short = more than 1e-3 below best; silent
# = code 0 and no warning. up/down are against the first arm.
#   Rscript dev/gpjoint-sum.R <arm order comma> <log> [<log> ...]
args <- commandArgs(TRUE)
order_arms <- strsplit(args[1], ",")[[1]]
files <- args[-1]
rows <- list()
put <- function(key, arm, ll, code, warn, el) {
  if (is.null(rows[[key]])) rows[[key]] <<- list()
  rows[[key]][[arm]] <<- list(ll = ll, code = code, warn = warn, el = el)
}
refs <- list()
for (f in files) {
  L <- readLines(f)
  arm <- sub("^ARM ([a-z0-9]+).*", "\\1", grep("^ARM ", L, value = TRUE)[1])
  for (l in grep("^REF ", L, value = TRUE)) {
    p <- strsplit(l, " +")[[1]]
    refs[[paste(p[2:6], collapse = " ")]] <- as.numeric(p[9])
  }
  for (l in grep("^GRID .* \\| ll ", L, value = TRUE)) {
    p <- strsplit(l, " \\| ")[[1]]
    key <- sub("^GRID ", "", p[1])
    q <- regmatches(p[2], regexec("ll (\\S+) c(\\d+) \\[(.*)\\] (\\S+)", p[2]))[[1]]
    put(key, arm, as.numeric(q[2]), as.integer(q[3]), q[4], as.numeric(q[5]))
  }
  for (l in grep("^TRY ", L, value = TRUE)) {
    p <- strsplit(l, " \\| ")[[1]]
    key <- sub("^TRY ", "", p[1])
    for (s in p[-c(1, length(p))]) {
      q <- regmatches(s, regexec("^(\\S+) (\\S+) c(\\d+) \\[(.*)\\] (\\S+)$", s))[[1]]
      if (length(q)) {
        put(key, q[2], as.numeric(q[3]), as.integer(q[4]), q[5], as.numeric(q[6]))
      }
    }
  }
}
keys <- names(rows)
cls <- vapply(strsplit(keys, " "), function(p) paste(p[1], p[2], sep = ":"), "")
cat(sprintf("ROWS %d | with ref %d\n", length(keys), sum(keys %in% names(refs))))
tab <- list()
shorts <- character(0)
for (i in seq_along(keys)) {
  k <- keys[i]
  r <- rows[[k]]
  if (!all(order_arms %in% names(r))) next
  lls <- vapply(order_arms, function(a) r[[a]]$ll, 0)
  best <- max(c(lls, refs[[k]]), na.rm = TRUE)
  for (a in order_arms) {
    x <- r[[a]]
    gap <- best - x$ll
    sh <- gap > 1e-3
    sil <- sh && x$code == 0L && !nzchar(x$warn)
    d <- x$ll - r[[order_arms[1]]]$ll
    chg <- x$code != r[[order_arms[1]]]$code ||
      x$warn != r[[order_arms[1]]]$warn
    tab[[length(tab) + 1L]] <- data.frame(
      key = k, cl = cls[i], arm = a, gap = gap, short = sh, silent = sil,
      up = d > 1e-3, down = d < -1e-3, chg = chg, notup_chg = chg && !(d > 1e-3),
      el = x$el)
    if (sil) shorts <- c(shorts, sprintf("SHORT %s %s %.6f c%d [%s] best %.6f gap %.3f",
                                         a, k, x$ll, x$code, x$warn, best, gap))
  }
}
tab <- do.call(rbind, tab)
summ <- function(t, lab) {
  for (a in order_arms) {
    u <- t[t$arm == a, ]
    e0 <- sum(t$el[t$arm == order_arms[1]])
    cat(sprintf(paste("SUM %-12s %-6s rows %3d | short %3d silent %3d worst %8.3f",
                      "| up %3d down %2d | warn/code changed %2d (not up %2d)",
                      "| wall %7.1f ratio %.3f\n"),
                lab, a, nrow(u), sum(u$short), sum(u$silent),
                if (any(u$silent)) max(u$gap[u$silent]) else 0,
                sum(u$up), sum(u$down), sum(u$chg), sum(u$notup_chg),
                sum(u$el), sum(u$el) / e0))
  }
}
for (cl in sort(unique(tab$cl))) summ(tab[tab$cl == cl, ], cl)
summ(tab, "ALL")
for (a in order_arms) {
  g <- tab$gap[tab$arm == a & tab$silent]
  cat(sprintf("SILENT %-6s | > 1: %d | > 5: %d | > 10: %d | > 20: %d | worst %.3f\n",
              a, sum(g > 1), sum(g > 5), sum(g > 10), sum(g > 20),
              if (length(g)) max(g) else 0))
}
for (i in which(tab$down)) {
  cat("DOWN", tab$arm[i], tab$key[i], sprintf("gap %.3f", tab$gap[i]), "\n")
}
for (i in which(tab$notup_chg)) {
  cat("CHANGED", tab$arm[i], tab$key[i], "\n")
}
writeLines(shorts)
