# Reviewer of lane gpjoint: every grid row, the reviewer's lane rerun
# (install8) against the base build's own log (rellib-r27) and its
# reference; and against the lane's own lane values (fgrid TRY logs).
#   Rscript gpjoint-rv-gridcmp.R
rd <- function(files, tag = "GRID") {
  out <- list()
  for (f in files) for (l in grep(paste0("^", tag, " .* \\| ll "), readLines(f), value = TRUE)) {
    p <- strsplit(l, " \\| ")[[1]]
    key <- sub(paste0("^", tag, " "), "", p[1])
    q <- regmatches(p[2], regexec("ll (\\S+) c(\\d+) \\[(.*)\\] (\\S+)", p[2]))[[1]]
    out[[key]] <- list(ll = as.numeric(q[2]), code = as.integer(q[3]), warn = q[4],
                       el = as.numeric(q[5]))
  }
  out
}
O <- "dev/gpjoint-out"
R <- "dev/reviews/gpjoint-rv-out"
base <- rd(Sys.glob(file.path(O, "grid-base-*.log")))
lane <- rd(Sys.glob(file.path(R, "grid-lane-*.log")))
refs <- list()
for (f in Sys.glob(file.path(O, "grid-base-*.log"))) {
  for (l in grep("^REF ", readLines(f), value = TRUE)) {
    p <- strsplit(l, " +")[[1]]
    refs[[paste(p[2:6], collapse = " ")]] <- as.numeric(p[9])
  }
}
# the lane's own lane values, from final2's TRY logs (install6)
try <- list()
for (f in file.path(O, c("fgrid-a.log", "fgrid-b.log", "fgrid-ctrl.log", "fgrid-prof.log"))) {
  if (!file.exists(f)) next
  for (l in grep("^TRY ", readLines(f), value = TRUE)) {
    p <- strsplit(l, " \\| ")[[1]]
    key <- sub("^TRY ", "", p[1])
    s <- grep("^lane ", p, value = TRUE)
    q <- regmatches(s, regexec("^lane (\\S+) c(\\d+) \\[(.*)\\]", s))[[1]]
    if (length(q)) try[[key]] <- list(ll = as.numeric(q[2]), code = as.integer(q[3]), warn = q[4])
  }
}
keys <- intersect(names(lane), names(base))
cat("ROWS lane", length(lane), "base", length(base), "common", length(keys),
    "with ref", sum(keys %in% names(refs)), "\n")
tab <- do.call(rbind, lapply(keys, function(k) {
  b <- base[[k]]; l <- lane[[k]]
  best <- max(b$ll, l$ll, refs[[k]] %||% -Inf)
  data.frame(key = k, cls = paste(strsplit(k, " ")[[1]][1:2], collapse = ":"),
             bll = b$ll, lll = l$ll, d = l$ll - b$ll,
             bsil = (best - b$ll > 1e-3) && b$code == 0 && !nzchar(b$warn),
             lsil = (best - l$ll > 1e-3) && l$code == 0 && !nzchar(l$warn),
             bgap = best - b$ll, lgap = best - l$ll,
             chg = b$code != l$code || b$warn != l$warn,
             bel = b$el, lel = l$el,
             bw = sprintf("c%d[%s]", b$code, b$warn),
             lw = sprintf("c%d[%s]", l$code, l$warn),
             tdiff = if (!is.null(try[[k]])) l$ll - try[[k]]$ll else NA,
             tchg = if (!is.null(try[[k]])) try[[k]]$code != l$code || try[[k]]$warn != l$warn else NA)
}))
for (cl in c(sort(unique(tab$cls)), "ALL")) {
  u <- if (cl == "ALL") tab else tab[tab$cls == cl, ]
  ctrl <- grepl("aniso1|hsmix", u$cls)
  if (cl == "ALL") u <- u[!ctrl, ]
  cat(sprintf("CMP %-12s rows %3d | silent base %2d (worst %6.3f) lane %2d (worst %6.3f) | up %2d down %2d | warn/code changed %2d (not up %2d) | wall ratio %.3f\n",
              cl, nrow(u), sum(u$bsil), max(c(0, u$bgap[u$bsil])), sum(u$lsil),
              max(c(0, u$lgap[u$lsil])), sum(u$d > 1e-3), sum(u$d < -1e-3),
              sum(u$chg), sum(u$chg & !(u$d > 1e-3)), sum(u$lel) / sum(u$bel)))
}
cat("\nROWS LOWER ON LANE (d < -1e-6)\n")
for (i in which(tab$d < -1e-6)) with(tab[i, ], cat(sprintf("DOWN %s | base %.6f %s | lane %.6f %s | d %.3e\n", key, bll, bw, lll, lw, d)))
cat("\nSILENT ON LANE, NOT SILENT ON BASE\n")
for (i in which(tab$lsil & !tab$bsil)) with(tab[i, ], cat(sprintf("NEWSILENT %s | base %.6f %s | lane %.6f %s | gap %.3f\n", key, bll, bw, lll, lw, lgap)))
cat("\nWARN/CODE CHANGED, NOT UP\n")
for (i in which(tab$chg & !(tab$d > 1e-3))) with(tab[i, ], cat(sprintf("CHG %s | base %.8f %s | lane %.8f %s\n", key, bll, bw, lll, lw)))
nu <- tab[!(tab$d > 1e-3) & !tab$chg, ]
r <- abs(nu$d) / pmax(1, abs(nu$bll))
cat(sprintf("\nNOTUP-UNCHANGED rows %d | largest relative difference %.3e at %s\n", nrow(nu), max(r), nu$key[which.max(r)]))
cat(sprintf("RELDIFF > 1e-8 on %d rows: %s\n", sum(r > 1e-8), paste(nu$key[r > 1e-8], collapse = "; ")))
cat("\nLANE RERUN vs LANE'S OWN LOG (install8 vs install6/7)\n")
w <- !is.na(tab$tdiff)
cat(sprintf("rows %d | |diff| > 1e-6: %d | warn/code differs: %d\n", sum(w), sum(abs(tab$tdiff[w]) > 1e-6), sum(tab$tchg[w])))
for (i in which(w & (abs(tab$tdiff) > 1e-6 | tab$tchg))) with(tab[i, ], cat(sprintf("REDIFF %s | rerun %.6f %s | lane log %.6f\n", key, lll, lw, lll - tdiff)))
cat("\nSILENT LANE LIST\n")
for (i in which(tab$lsil)) with(tab[i, ], cat(sprintf("LSIL %s | lane %.6f | gap %.3f | base %s gap %.3f\n", key, lll, lgap, bw, bgap)))
