# M1: which linear predictors hold a NULL X or Z in the frames the
# structure checks read; and as.matrix(NULL) on this R.
source("C:/Users/adf44/source/r/frmtmb-wt-olre/dev/olre-hdr.R")
set.seed(3)
n <- 60
d <- data.frame(x = rnorm(n), x2 = rep(c(0, 1), length.out = n),
                obs = factor(seq_len(n)), g1 = factor("a"))
d$y <- 1 + d$x + rnorm(n)
for (fo in list(bf(y ~ x + (1 | obs), sigma ~ x2),
                bf(y ~ a + b, a ~ 1, b ~ 0 + (1 | g1), nl = TRUE),
                bf(y ~ a + b, a ~ 1, b ~ 0 + (1 | g1), sigma ~ 0 + offset(x2), nl = TRUE))) {
  fr <- suppressWarnings(frm(fo, data = d, dry_run = "frame"))
  for (k in names(fr$linpreds)) {
    l <- fr$linpreds[[k]]
    cat(sprintf("%-50s %-8s X %s, Z %s, nl_body %s\n", deparse(fo$formula)[1], k,
                if (is.null(l$X)) "NULL" else paste(dim(l$X), collapse = "x"),
                if (is.null(l$Z)) "NULL" else paste(dim(l$Z), collapse = "x"),
                !is.null(l$nl_body)))
  }
}
cat("as.matrix(NULL):", tryCatch(paste(dim(as.matrix(NULL)), collapse = "x"),
                                 error = function(e) conditionMessage(e)), "\n")
