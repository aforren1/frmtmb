# Lane slopes2: the default arm of two dev/slopes2-p1.R runs (base, lib)
# against the best arm of both. Usage: Rscript dev/slopes2-p1cmp.R b a
a <- commandArgs(TRUE)
rd <- function(f) utils::read.delim(f, quote = "", comment.char = "")
b <- rd(a[1]); l <- rd(a[2])
stopifnot(identical(paste(b$design, b$seed), paste(l$design, l$seed)))
best <- pmax(b$ll_ref, b$ll_F, b$ll_T, b$ll_D, l$ll_ref, l$ll_F, l$ll_T,
             l$ll_D, na.rm = TRUE)
for (dn in unique(b$design)) {
  i <- b$design == dn
  f <- function(x) {
    sh <- best[i] - x$ll_D[i] > 1e-3
    sprintf("short %2d (silent %2d, max %.3g) warned at max %d, engaged %d",
            sum(sh), sum(sh & x$w_D[i] == 0), max(best[i] - x$ll_D[i]),
            sum(!sh & x$w_D[i] > 0), sum(x$as_D[i]))
  }
  cat(sprintf("%-13s n %d | base D: %s\n%-13s      | lib  D: %s\n", dn,
              sum(i), f(b), "", f(l)))
}
cat("lib D - base T log-likelihood, min", min(l$ll_D - b$ll_T),
    "max", max(l$ll_D - b$ll_T), "\n")
cat("time ratio lib D / base D: median", median(l$t_D / b$t_D), "\n")
