# Lane slopes2: summarize dev/slopes2-p1.R output. Short = more than 1e-3
# below the best arm. Usage: Rscript dev/slopes2-p1sum.R <tsv>
x <- utils::read.delim(commandArgs(TRUE)[1], quote = "", comment.char = "")
best <- pmax(x$ll_ref, x$ll_F, x$ll_T, x$ll_D, na.rm = TRUE)
for (arm in c("F", "T", "D")) {
  ll <- x[[paste0("ll_", arm)]]
  w <- x[[paste0("w_", arm)]]
  sh <- best - ll > 1e-3
  for (dn in unique(x$design)) {
    i <- x$design == dn
    cat(sprintf("%-13s %s n %d short %d (silent %d, warned %d) max %.3g | seeds short: %s\n",
                dn, arm, sum(i), sum(sh[i]), sum(sh[i] & w[i] == 0),
                sum(sh[i] & w[i] > 0), max(best[i] - ll[i]),
                paste(x$seed[i & sh], collapse = " ")))
  }
}
i <- best - x$ll_F > 1e-3
cat("F short: boundary message on", sum(x$bd_F[i] > 0), "of", sum(i),
    "; centered polish gain max", max(x$gainF[i], na.rm = TRUE), "\n")
print(x[i, c("design", "seed", "c_F", "w_F", "bd_F", "bd_T", "gcF", "gainF")])
