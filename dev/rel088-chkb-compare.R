# Check b of the 0.88.0 consolidation: for each fit the new build's
# standard-error check re-measured, its standard errors against the same
# fit (same call position, formula and rows) on rellib-r27, as new/old.
# Prints every fit with re-measured rows and flags a ratio outside
# 1 +- 1e-3.
#   Rscript dev/rel088-chkb-compare.R <dir with <file>-new.rds and -old.rds>
d <- commandArgs(trailingOnly = TRUE)[1]
files <- sub("-new\\.rds$", "", list.files(d, "-new\\.rds$"))
flag <- 0L
nfit <- 0L
for (f in files) {
  a <- readRDS(file.path(d, paste0(f, "-new.rds")))
  b <- readRDS(file.path(d, paste0(f, "-old.rds")))
  cat(sprintf("== %s: %d fits new, %d old\n", f, length(a), length(b)))
  for (i in seq_along(a)) {
    if (!length(a[[i]]$axis)) next
    nfit <- nfit + 1L
    if (i > length(b) || !identical(a[[i]]$formula, b[[i]]$formula) ||
          !identical(a[[i]]$n, b[[i]]$n)) {
      cat(sprintf("  fit %d %s: NO MATCH on 0.87.1\n", i, a[[i]]$formula))
      flag <- flag + 1L
      next
    }
    sn <- a[[i]]$se
    so <- b[[i]]$se
    r <- if (length(sn) == length(so)) sn / so else NA
    ax <- a[[i]]$axis
    idx <- which(names(sn) %in% ax | make.unique(names(sn)) %in% ax)
    out <- is.finite(r) & abs(r - 1) > 1e-3
    bad <- sum(out, na.rm = TRUE) + sum(xor(is.finite(sn), is.finite(so)))
    if (bad) flag <- flag + 1L
    cat(sprintf(
      "  fit %d %s n %s: ll new-old %.3g; re-measured [%s]; SE new/old %s to %s; NaN new %d old %d; outside 1e-3: %d %s\n",
      i, substr(a[[i]]$formula, 1, 60), a[[i]]$n, a[[i]]$ll - b[[i]]$ll,
      paste(ax, collapse = ","),
      format(min(r, na.rm = TRUE), digits = 7),
      format(max(r, na.rm = TRUE), digits = 7),
      sum(!is.finite(sn)), sum(!is.finite(so)), bad,
      if (any(out, na.rm = TRUE)) paste(sprintf("%s=%.6f", names(sn)[which(out)],
                                                 r[which(out)]),
                                         collapse = " ") else ""))
  }
}
cat(sprintf("CHKB fits re-measured %d, flagged %d\n", nfit, flag))
