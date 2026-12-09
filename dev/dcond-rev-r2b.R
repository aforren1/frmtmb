# Reviewer re-check 2: mixture-starts#34, every system's smallest
# directions and status after punch round 2 (harvest2), and the
# pre-punch2 copy if kept.
options(width = 200)
for (f in c("dev/dcond-out/harvest2/test-mixture-starts.R.rds",
            Sys.glob("dev/dcond-out/run3-pre-punch2/*.rds"),
            Sys.glob("dev/dcond-out/run3*/test-mixture-starts*.rds"))) {
  if (!file.exists(f)) next
  h <- readRDS(f); id <- "test-mixture-starts#34"
  if (is.null(h$rows[[id]])) next
  cat("\n==", f, "\n")
  print(h$rows[[id]][, intersect(c("system", "built", "finite", "nbelow", "nflat", "same_as"), names(h$rows[[id]]))])
  d <- h$detail[[id]]
  for (s in names(d)) {
    x <- d[[s]]; if (!is.data.frame(x)) next
    print(cbind(system = s, x[order(abs(x$lambda))[1:2], c("k", "lambda", "c", "u", "path", "verdict")]))
  }
}
cat("DONE\n")
