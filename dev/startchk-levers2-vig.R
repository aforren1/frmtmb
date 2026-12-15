# Lane startchk: per lever, the vignette checks whose result the prefix
# changes, split into moves lost and others, and the slow fits' fate.
#   bash dev/fitcorpus/rscript.sh dev/startchk-levers2-vig.R <checks files...>
cat("RTMB", as.character(utils::packageVersion("RTMB", lib.loc = "C:/Users/adf44/source/r/rellib-r31")), "\n")
tol <- 1e-3
num <- function(x) suppressWarnings(as.numeric(x))
check_on <- function(r, vfit, L) {
  v <- r$value[seq_len(L)]
  ok <- is.finite(v) & r$admitted[seq_len(L)] %in% 1
  idx <- seq_len(L)[ok]; v <- v[ok]
  va <- c(vfit, v); best <- min(va)
  moved <- length(v) > 0 && min(v) < vfit - tol
  list(moved = moved, best = if (moved) idx[which.min(v)] else NA,
       vbest = best, agree = sum(va <= best + tol) >= 2L)
}
reaches <- function(r, vfit) is.finite(r$value) & r$admitted %in% 1 & r$value <= vfit + tol
levers <- list("k = 4" = function(r, v) 4L, "k = 8" = function(r, v) 8L,
               "k = 12" = function(r, v) 12L)
for (m in 2:4) levers[[sprintf("stop after %d reach", m)]] <- local({
  m_ <- m; function(r, v) { h <- which(reaches(r, v)); if (length(h) >= m_) h[m_] else nrow(r) } })
for (m in c(2L, 4L)) levers[[sprintf("first %d all reach", m)]] <- local({
  m_ <- m; function(r, v) if (nrow(r) > m_ && all(reaches(r, v)[seq_len(m_)])) m_ else nrow(r) })
g <- function(line, key) {
  m <- regmatches(line, regexpr(paste0("[|] ", key, " [^|]*"), line))
  if (length(m)) trimws(sub(paste0("^[|] ", key, " "), "", m)) else ""
}
for (f in commandArgs(TRUE)) {
  L0 <- readLines(f)
  lab <- trimws(sub("^CHECK [0-9.]+ s [|] ([^|]*) [|].*", "\\1", L0))
  secs <- num(sub("^CHECK ([0-9.]+) s.*", "\\1", L0))
  R <- lapply(L0, function(line) {
    val <- trimws(strsplit(g(line, "values"), ",")[[1]])
    adm <- trimws(strsplit(g(line, "admitted"), ",")[[1]])
    data.frame(sec = num(strsplit(g(line, "sec"), ",")[[1]]),
               value = num(ifelse(val == "-", NA, val)), admitted = num(adm))
  })
  vf <- num(vapply(L0, g, "", key = "vfit"))
  full <- Map(function(r, v) check_on(r, v, nrow(r)), R, vf)
  slow <- order(-secs)[1:2]
  cat(sprintf("== %s: %d checks, %d moved; slowest: %s (%.1f s, moved %s), %s (%.1f s, moved %s)\n",
              basename(f), length(L0), sum(vapply(full, `[[`, NA, "moved")),
              substr(lab[slow[1]], 1, 40), secs[slow[1]], full[[slow[1]]]$moved,
              substr(lab[slow[2]], 1, 40), secs[slow[2]], full[[slow[2]]]$moved))
  for (nm in names(levers)) {
    lost <- 0; lower <- 0; agl <- 0; other <- 0; sv <- 0; sl <- character(0)
    for (i in seq_along(R)) {
      L <- min(levers[[nm]](R[[i]], vf[i]), nrow(R[[i]]))
      sv <- sv + sum(R[[i]]$sec[seq_len(nrow(R[[i]])) > L])
      p <- check_on(R[[i]], vf[i], L)
      fu <- full[[i]]
      if (!identical(p[c("moved", "best", "agree")], fu[c("moved", "best", "agree")])) {
        if (fu$moved && !p$moved) lost <- lost + 1 else
          if (fu$moved && p$vbest > fu$vbest + tol) lower <- lower + 1 else
            if (isTRUE(fu$agree) && !p$agree) agl <- agl + 1 else other <- other + 1
        if (i %in% slow) sl <- c(sl, substr(lab[i], 1, 12))
      }
    }
    cat(sprintf("  %-20s saved %6.1f s | moves lost %d | moved lower %d | agree lost %d | best start only %d | slow fits changed: %s\n",
                nm, sv, lost, lower, agl, other, if (length(sl)) paste(sl, collapse = ", ") else "none"))
  }
}
cat("VIG DONE\n")
