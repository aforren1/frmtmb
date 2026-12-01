# Lane smoothsd: the smooth fits of dev/smoothsd-timed-*-out/ without the
# lane's own test file (which the before arm cannot run to its end).
for (arm in c("before", "after")) {
  x <- grep("^FIT ", unlist(lapply(Sys.glob(sprintf(
    "dev/smoothsd-timed-%s-out/*.txt", arm)), readLines)), value = TRUE)
  x <- x[grepl("smooth=1", x) & !grepl("test-smooth-sd-refit", x)]
  t <- as.numeric(sub(".* t=([0-9.]+) .*", "\\1", x))
  s <- as.numeric(sub(".* ssr_t=([0-9.]+) .*", "\\1", x))
  q <- function(v, p) unname(quantile(v, p))
  cat(sprintf(paste0("%s: smooth fits %d, time median %.3f p90 %.3f ",
                     "mean %.4f s; in the refit median %.3f p90 %.3f ",
                     "max %.3f s\n"), arm, length(t), median(t), q(t, .9),
              mean(t), median(s), q(s, .9), max(s)))
}
