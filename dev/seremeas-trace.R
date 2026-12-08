# Lane seremeas: run one test file with se_axis_remeasure() traced. Each
# call appends one line per outer parameter to <out.tsv>: the file, the
# call's number, the row, its diagonal, its noise (largest entry of E in
# the row), the largest diagonal, the largest entry of the row in the
# optimizer's units, the resolution of every other row (largest
# |d_j| / ne_j over j != i), and whether the call changed that row.
#   Rscript dev/seremeas-trace.R <base|lane> <pkg> <test file> <out.tsv>
a <- commandArgs(trailingOnly = TRUE)
arm <- a[1]
pkg <- a[2]
tf <- normalizePath(a[3])
out <- file.path(normalizePath("."), a[4])
lib <- c(if (arm == "lane") "C:/Users/adf44/source/r/wt-seremeas-lib",
         "C:/Users/adf44/source/r/rellib-r27",
         "C:/Users/adf44/AppData/Local/R/win-library/4.6")
.libPaths(lib)
suppressMessages(library(testthat))
suppressMessages(library(frmtmb))
suppressMessages(library(pkg, character.only = TRUE))
cat("lib:", dirname(find.package("frmtmb")), format(packageVersion("frmtmb")),
    "brms", format(packageVersion("brms")), "file", basename(tf), "\n")
ns <- asNamespace("frmtmb")
orig <- get("se_axis_remeasure", ns)
ncall <- 0L
wrap <- function(fit, H, E) {
  ncall <<- ncall + 1L
  r <- orig(fit, H, E)
  np <- NROW(H)
  if (!np) return(r)
  E0 <- if (is.null(E)) matrix(0, np, np) else E
  d <- diag(H)
  ne <- apply(abs(E0), 1L, max)
  big <- max(abs(d[is.finite(d)]), 0)
  u <- fit$par_units %||% rep(1, np)
  rm <- apply(abs(H * outer(u, u)), 1L, max)
  res <- abs(d) / ne
  other <- vapply(seq_len(np), function(i) {
    v <- res[-i]
    v <- v[is.finite(v)]
    if (length(v)) max(v) else NA_real_
  }, 0)
  ch <- if (is.null(r)) logical(np) else {
    vapply(seq_len(np), function(i) !identical(r$H[i, ], H[i, ]), NA)
  }
  nm <- rownames(H) %||% rep("", np)
  lines <- sprintf("%s\t%d\t%d\t%s\t%.4e\t%.4e\t%.4e\t%.4e\t%.4e\t%s\t%s",
                   basename(tf), ncall, seq_len(np), nm, d, ne, big, rm,
                   other, ch, is.null(E))
  cat(lines, sep = "\n", file = out, append = TRUE)
  r
}
`%||%` <- function(a, b) if (is.null(a)) b else a
environment(wrap) <- environment()
unlockBinding("se_axis_remeasure", ns)
assign("se_axis_remeasure", wrap, envir = ns)
lockBinding("se_axis_remeasure", ns)
res <- testthat::test_file(tf, package = pkg, env = testthat::test_env(pkg),
                           reporter = "silent")
df <- as.data.frame(res)
cat(sprintf("RESULT %s pass %d fail %d error %d skip %d warn %d calls %d\n",
            basename(tf), sum(df$passed), sum(df$failed), sum(df$error),
            sum(df$skipped), sum(df$warning), ncall))
