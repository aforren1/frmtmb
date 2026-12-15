# Lane startchk: does each replayed draw's check (k = L) read as the
# prefix of its join-m6 record predicts? moved and reach, draw by draw.
#   bash dev/fitcorpus/rscript.sh dev/startchk-levers2-verify.R
source("dev/startchk-corpus/lib.R")
cat("RTMB", as.character(utils::packageVersion("RTMB", lib.loc = "C:/Users/adf44/source/r/rellib-r31")), "\n")
tol <- 1e-3
num <- function(x) suppressWarnings(as.numeric(x))
N <- fc_read_tsv("dev/startchk-out/join-m6/results.tsv")
ev <- function(s, f) sub(paste0(".*(^|;)", f, "=([^;]*).*"), "\\2", s)
pred <- function(i, L) {
  p <- strsplit(strsplit(N$starts_runs[i], "|", fixed = TRUE)[[1]], ":", fixed = TRUE)
  v <- num(vapply(p, `[`, "", 5))[seq_len(L)]
  a <- num(vapply(p, `[`, "", 6))[seq_len(L)]
  vf <- num(N$starts_vfit[i])
  v <- v[is.finite(v) & a %in% 1]
  va <- c(vf, v)
  best <- min(va)
  c(moved = length(v) > 0 && min(v) < vf - tol, reach = sum(va <= best + tol))
}
n <- 0; bad <- 0
for (d in list.dirs("dev/startchk-out/lev", recursive = FALSE)) {
  X <- fc_read_tsv(file.path(d, "results.tsv"))
  for (j in seq_len(nrow(X))) {
    i <- which(N$id == X$id[j] & N$k == X$k[j])
    L <- as.integer(ev(X$starts_ev[j], "k"))
    pr <- pred(i, L)
    got <- c(moved = as.logical(ev(X$starts_ev[j], "moved")),
             reach = as.integer(ev(X$starts_ev[j], "reach")))
    n <- n + 1
    if (!identical(as.numeric(pr), as.numeric(got))) {
      bad <- bad + 1
      cat(sprintf("MISMATCH %s %s k%s L %d: predicted moved %s reach %d, replay moved %s reach %d\n",
                  basename(d), X$id[j], X$k[j], L, as.logical(pr[1]), pr[2], got[1], got[2]))
    }
  }
}
cat("replayed rows", n, "mismatches", bad, "\nVERIFY DONE\n")
