# Lane smoothsd: summary of dev/smoothsd-timed-{before,after}-out/. Per
# arm: files, RESULT counts, fits with a smooth, their time (median,
# 90th percentile), the time inside smooth_sd_refit(), and every fit the
# refit moved. Then, file by file, the fits whose log-likelihood differs
# between the arms (matched by order within the file).
rd <- function(arm) {
  fs <- Sys.glob(sprintf("dev/smoothsd-timed-%s-out/*.txt", arm))
  fits <- list(); res <- character(0)
  for (f in fs) {
    L <- readLines(f, warn = FALSE)
    r <- grep("^RESULT", L, value = TRUE)
    res <- c(res, if (length(r)) r else
      paste("RESULT", basename(f), "NO RESULT LINE"))
    x <- grep("^FIT ", L, value = TRUE)
    if (!length(x)) next
    g <- function(re) sub(re, "\\1", x)
    fits[[f]] <- data.frame(file = g("^FIT ([^ ]+) .*"),
                            i = as.integer(g("^FIT [^ ]+ ([0-9]+) .*")),
                            smooth = g(".* smooth=([01]) .*") == "1",
                            t = as.numeric(g(".* t=([0-9.]+) .*")),
                            ssr = as.numeric(g(".* ssr_t=([0-9.]+) .*")),
                            moved = g(".* moved=([^ ]+) .*"),
                            ll = as.numeric(g(".* ll=([^ ]+)$")))
  }
  list(fits = do.call(rbind, fits), res = res)
}
q90 <- function(x) unname(stats::quantile(x, 0.9))
B <- rd("before"); A <- rd("after")
for (arm in c("before", "after")) {
  X <- if (arm == "before") B else A
  s <- X$fits[X$fits$smooth, ]
  cat(sprintf(paste0("%s: files %d, fits %d, with a smooth %d: median %.3f ",
                     "p90 %.3f s; in the refit median %.3f p90 %.3f s; ",
                     "moved %d\n"),
              arm, length(X$res), nrow(X$fits), nrow(s), median(s$t),
              q90(s$t), median(s$ssr), q90(s$ssr), sum(s$moved != "-")))
}
cat("\nmoved fits (after):\n")
m <- A$fits[A$fits$moved != "-", ]
print(m, row.names = FALSE)
cat("\nRESULT lines that differ between the arms:\n")
rb <- sort(B$res); ra <- sort(A$res)
print(setdiff(ra, rb)); print(setdiff(rb, ra))
cat("\nfits whose log-likelihood differs (after - before), same file and",
    "order:\n")
k <- merge(B$fits, A$fits, by = c("file", "i"), suffixes = c(".b", ".a"))
k$d <- k$ll.a - k$ll.b
dd <- k[is.finite(k$d) & abs(k$d) > 1e-8 * pmax(1, abs(k$ll.b)) |
          xor(is.finite(k$ll.a), is.finite(k$ll.b)), ]
print(dd[, c("file", "i", "smooth.b", "ll.b", "ll.a", "d", "moved.a")],
      row.names = FALSE)
cat(sprintf("fits matched %d, before %d, after %d\n", nrow(k), nrow(B$fits),
            nrow(A$fits)))
