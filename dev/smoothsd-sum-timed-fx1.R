# Lane smoothsd, fix round 1: summary of
# dev/smoothsd-timed-{before,after}<tag>-out/ (dev/smoothsd-timed.sh with
# SMOOTHSD_TAG). Per arm: fits, fits with a smooth and their time
# (median, 90th percentile), the time inside smooth_sd_refit(); then
# every fit whose log-likelihood differs between the arms, matched by
# file and order, marked by whether the refit moved it; then the RESULT
# lines that differ.
# Usage: Rscript dev/smoothsd-sum-timed-fx1.R [tag]
a <- commandArgs(TRUE)
tag <- if (length(a)) a[1] else "-fx1"
rd <- function(arm) {
  fs <- Sys.glob(sprintf("dev/smoothsd-timed-%s%s-out/*.txt", arm, tag))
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
                            ll = suppressWarnings(
                              as.numeric(g(".* ll=([^ ]+)$"))))
  }
  list(fits = do.call(rbind, fits), res = res)
}
q90 <- function(x) unname(stats::quantile(x, 0.9))
B <- rd("before"); A <- rd("after")
own <- "test-smooth-sd-refit.R"
for (arm in c("before", "after")) {
  X <- if (arm == "before") B else A
  s <- X$fits[X$fits$smooth & X$fits$file != own, ]
  cat(sprintf(paste0("%s: files %d, fits %d; with a smooth (not %s) %d: ",
                     "median %.3f p90 %.3f s; in the refit median %.3f ",
                     "p90 %.3f max %.3f s; moved %d\n"),
              arm, length(X$res), nrow(X$fits), own, nrow(s), median(s$t),
              q90(s$t), median(s$ssr), q90(s$ssr), max(s$ssr),
              sum(s$moved != "-")))
}
cat("\nRESULT lines that differ between the arms:\n")
print(setdiff(sort(A$res), sort(B$res)))
print(setdiff(sort(B$res), sort(A$res)))
k <- merge(B$fits, A$fits, by = c("file", "i"), suffixes = c(".b", ".a"))
k$d <- k$ll.a - k$ll.b
dd <- k[(is.finite(k$d) & abs(k$d) > 1e-8 * pmax(1, abs(k$ll.b))) |
          xor(is.finite(k$ll.a), is.finite(k$ll.b)), ]
dd$by_refit <- dd$moved.a != "-"
cat(sprintf(paste0("\nfits matched %d (before %d, after %d); log-likelihood ",
                   "differs on %d: %d moved by the refit, %d not\n"),
            nrow(k), nrow(B$fits), nrow(A$fits), nrow(dd),
            sum(dd$by_refit), sum(!dd$by_refit)))
print(dd[order(dd$by_refit, dd$file, dd$i),
         c("file", "i", "smooth.b", "ll.b", "ll.a", "d", "moved.a")],
      row.names = FALSE)
