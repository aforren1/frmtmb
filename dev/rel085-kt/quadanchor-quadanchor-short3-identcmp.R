# rel085 key-table copy (lane quadanchor) of dev/reviews/quadanchor-short3-identcmp.R.
# Edits to the lane script (paths, libraries and the lib: line only;
# every computation, seed and design is unchanged):
#   - none (the queue passes the two .rds paths under dev/rel085-log/kt)
# ----- original script follows -----
# Short check 3 of lane quadanchor: compare quadanchor-short3-ident.R's
# two arms fit by fit: identical() estimates and logLik, the same
# warnings, and the time ratio.
#   Rscript quadanchor-short3-identcmp.R <base.rds> <lib.rds>
a <- commandArgs(TRUE)
b <- readRDS(a[1])
l <- readRDS(a[2])
n_same <- 0L
n_diff <- 0L
tb <- tl <- numeric()
for (k in names(b)) {
  x <- b[[k]]
  y <- l[[k]]
  if (!is.null(x$err) || !is.null(y$err)) {
    same <- identical(x$err, y$err)
    cat(sprintf("CMP %-34s error base %s lane %s %s\n", k,
                !is.null(x$err), !is.null(y$err),
                if (same) "same" else "DIFF"))
    if (same) n_same <- n_same + 1L else n_diff <- n_diff + 1L
    next
  }
  same <- identical(x$par, y$par) && identical(x$ll, y$ll) &&
    identical(sort(unique(x$w)), sort(unique(y$w)))
  if (same) n_same <- n_same + 1L else n_diff <- n_diff + 1L
  tb <- c(tb, x$time)
  tl <- c(tl, y$time)
  if (!same || y$time > 1.5 * x$time + 0.2) {
    cat(sprintf("CMP %-34s %s dll %.2e dpar %.2e time base %.2f lane %.2f warn base %s lane %s\n",
                k, if (same) "same" else "DIFF", y$ll - x$ll,
                max(abs(y$par - x$par)), x$time, y$time,
                paste(unique(x$w), collapse = ","),
                paste(unique(y$w), collapse = ",")))
  }
}
cat(sprintf("TOTAL fits %d identical %d differ %d; time base %.1f s lane %.1f s (ratio %.2f)\n",
            n_same + n_diff, n_same, n_diff, sum(tb), sum(tl),
            sum(tl) / sum(tb)))
