# Lane nlpole: the acceptance table of dev/nlpole-repro.R, generated from
# two of its logs: per ROW tag, the shortfall below the exact profile
# maximum and the conditions on each arm. "silent" is no warning and no
# message; "said" a message only; "warned" a warning.
#   Rscript dev/nlpole-table.R <before log> <after log>
a <- commandArgs(TRUE)
rd <- function(f) {
  l <- grep("^ROW ", readLines(f), value = TRUE)
  tag <- sub("^ROW (.*?) [|] ll .*$", "\\1", l, perl = TRUE)
  short <- as.numeric(sub("^.*short ([-0-9.]+).*$", "\\1", l))
  w <- sub("^.*[|] warn (\\S+) msg (\\S+) [|].*$", "\\1", l, perl = TRUE)
  m <- sub("^.*[|] warn (\\S+) msg (\\S+) [|].*$", "\\2", l, perl = TRUE)
  cond <- ifelse(w != "-", "warned", ifelse(m != "-", "said", "silent"))
  data.frame(tag = sub(" pole .*$", "", tag), short = short, cond = cond,
             w = w, m = m)
}
b <- rd(a[1]); f <- rd(a[2])
stopifnot(identical(b$tag, f$tag))
cat("| design, seed | before: short | before | after: short | after |\n")
cat("|---|---|---|---|---|\n")
for (i in seq_len(nrow(b))) {
  cat(sprintf("| %s | %.3f | %s | %.3f | %s |\n", b$tag[i], max(b$short[i], 0) + 0,
              b$cond[i], max(f$short[i], 0) + 0, f$cond[i]))
}
for (d in unique(sub(" [0-9]+$", "", b$tag))) {
  k <- sub(" [0-9]+$", "", b$tag) == d
  cat(sprintf(paste0("SUM %s: %d rows; before short above 0.001 on %d ",
                     "(%d silent), after on %d (%d silent)\n"), d, sum(k),
              sum(b$short[k] > 1e-3), sum(b$short[k] > 1e-3 &
                                            b$cond[k] == "silent"),
              sum(f$short[k] > 1e-3), sum(f$short[k] > 1e-3 &
                                            f$cond[k] == "silent")))
}
