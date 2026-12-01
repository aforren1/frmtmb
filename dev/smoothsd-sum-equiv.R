# Lane smoothsd: summary of dev/smoothsd-equiv-{before,after}-out/. Per
# pair: the verdict of each arm and of the record
# (dev/equiv-data/results.tsv), the fits, those with a smooth, the
# moved ones, and the log-likelihoods that differ; then the time per
# fit with a smooth over every pair (median, 90th percentile).
rec <- read.delim("dev/equiv-data/results.tsv", stringsAsFactors = FALSE)
# Usage: Rscript dev/smoothsd-sum-equiv.R [tag]
tag <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else ""
fits <- function(arm, id) {
  f <- sprintf("dev/smoothsd-equiv-%s%s-out/%s.log", arm, tag, id)
  x <- grep("^FIT ", readLines(f, warn = FALSE), value = TRUE)
  g <- function(re) sub(re, "\\1", x)
  data.frame(i = as.integer(g("^FIT [^ ]+ ([0-9]+) .*")),
             smooth = g(".* smooth=([01]) .*") == "1",
             t = as.numeric(g(".* t=([0-9.]+) .*")),
             ssr = as.numeric(g(".* ssr_t=([0-9.]+) .*")),
             moved = g(".* moved=([^ ]+) .*"),
             ll = suppressWarnings(as.numeric(g(".* ll=([^ ]+)$"))))
}
verdict <- function(arm, id) {
  f <- sprintf("dev/smoothsd-equiv-%s%s-out/%s.tsv", arm, tag, id)
  if (!file.exists(f)) return("NO TSV")
  read.delim(f, stringsAsFactors = FALSE)$verdict
}
ids <- sub("[.]log$", "", basename(Sys.glob(
  paste0("dev/smoothsd-equiv-after", tag, "-out/p*.log"))))
all <- list()
for (id in ids) {
  b <- fits("before", id); a <- fits("after", id)
  k <- merge(b, a, by = "i", suffixes = c(".b", ".a"))
  dl <- k$ll.a - k$ll.b
  nd <- sum(is.finite(dl) & abs(dl) > 1e-8 * pmax(1, abs(k$ll.b)))
  cat(sprintf(paste0("%s record %-22s before %-22s after %-22s fits %d/%d ",
                     "smooth %d moved %d ll differs %d\n"), id,
              rec$verdict[rec$id == id], verdict("before", id),
              verdict("after", id), nrow(b), nrow(a), sum(a$smooth),
              sum(a$moved != "-"), nd))
  all[[id]] <- k
}
k <- do.call(rbind, all)
s <- k[k$smooth.a, ]
q <- function(v) unname(quantile(v, 0.9))
cat(sprintf(paste0("fits with a smooth %d: before median %.3f p90 %.3f s; ",
                   "after median %.3f p90 %.3f s; in the refit median ",
                   "%.3f p90 %.3f max %.3f s\n"), nrow(s), median(s$t.b),
            q(s$t.b), median(s$t.a), q(s$t.a), median(s$ssr.a),
            q(s$ssr.a), max(s$ssr.a)))
