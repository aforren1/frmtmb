# Lane gpjoint, item 3: summary of dev/gpjoint-cost.R logs. Per class and
# n: wall of the copy arm (the build's ladder) and of the off arm, their
# ratio, the share of the wall inside gp_profile_relin(), the ladder's
# evaluations by kind, and the rows the ladder moved (copy above off by
# more than 1e-3). Then, for a cap of D down steps, the rows whose first
# step above the fit lies within the cap, and the evaluations the cap
# would not run.
#   Rscript dev/gpjoint-costsum.R <log> [<log> ...]
L <- unlist(lapply(commandArgs(TRUE), readLines))
L <- grep("^COST [^ ]+ [^ ]+ [0-9]+ [0-9]+ ", L, value = TRUE)
rows <- lapply(L, function(l) {
  p <- strsplit(l, " \\| ")[[1]]
  id <- strsplit(sub("^COST ", "", p[1]), " ")[[1]]
  ll <- as.numeric(regmatches(p[2], gregexpr("-?[0-9.]+", p[2]))[[1]])
  wl <- as.numeric(regmatches(p[3], gregexpr("[0-9.]+", p[3]))[[1]])
  pr <- as.numeric(sub("prof ", "", p[4]))
  st <- sub("^steps ?", "", p[6])
  st <- if (nzchar(st)) strsplit(st, " ")[[1]] else character(0)
  sp <- do.call(rbind, lapply(st, function(s) {
    m <- regmatches(s, regexec("^([ud])(\\d+):it(\\S+)/ev(\\d+)/d(\\S+)$", s))[[1]]
    data.frame(dir = m[2], k = as.integer(m[3]), ev = as.integer(m[5]),
               d = as.numeric(m[6]))
  }))
  list(cl = id[1], cn = id[2], n = id[3], seed = id[4], copy = ll[1],
       off = ll[2], wc = wl[1], wo = wl[2], prof = pr, steps = sp)
})
for (key in unique(vapply(rows, function(r) paste(r$cl, r$n), ""))) {
  rr <- Filter(function(r) paste(r$cl, r$n) == key, rows)
  wc <- sum(vapply(rr, `[[`, 0, "wc"))
  wo <- sum(vapply(rr, `[[`, 0, "wo"))
  pr <- sum(vapply(rr, `[[`, 0, "prof"))
  sp <- do.call(rbind, lapply(rr, `[[`, "steps"))
  mv <- sum(vapply(rr, function(r) r$copy > r$off + 1e-3, NA))
  dn <- sum(vapply(rr, function(r) r$copy < r$off - 1e-3, NA))
  cat(sprintf(paste("COSTSUM %s rows %d | wall copy %.2f off %.2f ratio %.3f |",
                    "prof %.2f (%.3f of copy) | evals %d: first %d later %d",
                    "down past 6th %d | moved up %d down %d\n"),
              key, length(rr), wc, wo, wc / wo, pr, pr / wc,
              if (is.null(sp)) 0L else sum(sp$ev),
              if (is.null(sp)) 0L else sum(sp$ev[sp$k == 1L]),
              if (is.null(sp)) 0L else sum(sp$ev[sp$k > 1L]),
              if (is.null(sp)) 0L else sum(sp$ev[sp$dir == "d" & sp$k > 6L]),
              mv, dn))
}
for (r in rows) {
  if (r$copy > r$off + 1e-3) {
    s <- r$steps
    hit <- s[s$d > 0, , drop = FALSE]
    cat(sprintf("MOVED %s %s %s %s | copy %.6f off %.6f | above at %s\n",
                r$cl, r$cn, r$n, r$seed, r$copy, r$off,
                paste(sprintf("%s%d(%.3f)", hit$dir, hit$k, hit$d),
                      collapse = " ")))
  }
}
sp <- do.call(rbind, lapply(rows, `[[`, "steps"))
for (D in c(4L, 5L, 6L, 7L, 8L)) {
  kept <- sum(vapply(rows, function(r) {
    if (!(r$copy > r$off + 1e-3)) return(FALSE)
    s <- r$steps
    any(s$d > 0 & (s$dir == "u" | s$k <= D))
  }, NA))
  cut <- sum(sp$ev[sp$dir == "d" & sp$k > D])
  cat(sprintf("CAP down %d | moved rows still found %d | evals cut %d of %d (%.3f)\n",
              D, kept, cut, sum(sp$ev), cut / sum(sp$ev)))
}
# a direction that stops at its first step more than M below the fit: the
# rows whose first step above the fit it still reaches, and the
# evaluations of the steps it would not run
for (M in c(3, 5, 8, 10, 15, 20, 40)) {
  kept <- 0L
  moved <- 0L
  cut <- 0
  tot <- 0
  worst_dip <- 0
  for (r in rows) {
    s <- r$steps
    if (is.null(s)) next
    tot <- tot + sum(s$ev)
    # ladders: a new one starts at each u1; a direction is a run of u or d
    lad <- cumsum(s$dir == "u" & s$k == 1L)
    grp <- paste(lad, s$dir)
    drop <- logical(nrow(s))
    hit_kept <- FALSE
    for (gname in unique(grp)) {
      ii <- which(grp == gname)
      first_far <- which(s$d[ii] < -M)[1]
      if (!is.na(first_far) && first_far < length(ii)) {
        drop[ii[(first_far + 1L):length(ii)]] <- TRUE
      }
    }
    cut <- cut + sum(s$ev[drop])
    if (r$copy > r$off + 1e-3) {
      moved <- moved + 1L
      if (any(s$d > 0 & !drop)) kept <- kept + 1L
      # the deepest step before the first one above the fit, per direction
      for (gname in unique(grp)) {
        ii <- which(grp == gname)
        h <- which(s$d[ii] > 0)[1]
        if (!is.na(h) && h > 1L) worst_dip <- min(worst_dip, min(s$d[ii][1:(h - 1L)]))
      }
    }
  }
  cat(sprintf(paste("DROP M %g | moved rows still found %d of %d | evals cut %d",
                    "of %d (%.3f) | deepest step before a hit %.3f\n"),
              M, kept, moved, cut, tot, cut / tot, worst_dip))
}
