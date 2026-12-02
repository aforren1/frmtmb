# Lane smallsilent, item 6062: a prototype of ad_min()/ad_max() that is
# exact on both sides, against the old form, on the tape: value,
# gradient and Hessian, bitwise, over a grid of (x, m).
#   Rscript dev/smallsilent-helper-proto.R
.libPaths(c("C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(RTMB))
old_pos <- function(u) 0.5 * (u + abs(u))
old_min <- function(x, m) x - old_pos(x - m)
old_max <- function(x, m) x + old_pos(m - x)
new_min <- function(x, m) {
  d <- x - m
  a <- abs(d)
  p <- 0.5 * (d + a)
  i <- p / (a + 1e-300)
  (x - p) * (1 - i) + m * i
}
new_max <- function(x, m) {
  d <- m - x
  a <- abs(d)
  p <- 0.5 * (d + a)
  i <- p / (a + 1e-300)
  (x + p) * (1 - i) + m * i
}
ev <- function(f, x, m) {
  tp <- RTMB::MakeTape(function(p) f(p[1], p[2]), c(x, m))
  p <- c(x, m)
  list(v = tp(p), g = as.vector(tp$jacobian(p)),
       h = as.vector(tp$jacfun()$jacobian(p)), dbl = f(x, m))
}
vals <- c(0, 1e-310, 1e-300, 1e-290, 1e-200, 1e-20, 6.5e-6, 0.1, 0.69, 1,
          3, 700, 1e15, 2^53, 1e16, 1e17, 9e18, 1e19, 1e40, 1e300)
vals <- sort(unique(c(vals, -vals)))
ms <- c(-700, -1, -1 + 1e-15, 0, 0.69, 1, 12, 150, 600)
n <- 0
same_old_exact <- 0
old_exact <- 0
new_exact <- 0
grad_ok <- 0
hess_zero <- 0
bad <- character()
for (nm in c("min", "max")) {
  fo <- if (nm == "min") old_min else old_max
  fn <- if (nm == "min") new_min else new_max
  ref <- if (nm == "min") min else max
  for (m in ms) for (x in vals) {
    n <- n + 1
    o <- ev(fo, x, m)
    w <- ev(fn, x, m)
    tr <- ref(x, m)
    oe <- identical(o$v, tr)
    ne <- identical(w$v, tr) && identical(w$dbl, tr)
    old_exact <- old_exact + oe
    new_exact <- new_exact + ne
    # the exact gradient: 1 to the side that is the result, 0 to the
    # other; at a tie the old form's 0.5 and 0.5
    gx <- if (x == m) 0.5 else as.numeric(if (nm == "min") x < m else x > m)
    gref <- c(gx, 1 - gx)
    if (oe && identical(o$v, w$v) && identical(o$g, w$g) &&
        identical(o$h, w$h)) same_old_exact <- same_old_exact + 1
    if (identical(w$g, gref)) grad_ok <- grad_ok + 1 else
      bad <- c(bad, sprintf("%s x %g m %g grad %s", nm, x, m,
                            paste(w$g, collapse = " ")))
    if (all(w$h == 0)) hess_zero <- hess_zero + 1 else
      bad <- c(bad, sprintf("%s x %g m %g hess %s", nm, x, m,
                            paste(signif(w$h, 3), collapse = " ")))
    if (oe && !identical(o$g, w$g))
      bad <- c(bad, sprintf("%s x %g m %g old-exact grad old %s new %s", nm,
                            x, m, paste(o$g, collapse = " "),
                            paste(w$g, collapse = " ")))
    if (!ne) bad <- c(bad, sprintf("%s x %g m %g new value %.17g want %.17g",
                                   nm, x, m, w$v, tr))
  }
}
cat(sprintf("POINTS %d old_exact %d new_exact %d same_where_old_exact %d\n",
            n, old_exact, new_exact, same_old_exact))
cat(sprintf("GRAD_EXACT %d HESS_ZERO %d\n", grad_ok, hess_zero))
cat(head(bad, 60), sep = "\n")
cat("\ndone\n")
