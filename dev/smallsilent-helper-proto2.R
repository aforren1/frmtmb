# Lane smallsilent, item 6062: the second prototype of ad_min() and
# ad_max(), exact on both sides by the rounding error of x - m (Knuth's
# TwoSum), against the old form and the first prototype's blend, on the
# tape: value, gradient and Hessian, bitwise, over a grid of (x, m), at
# ties and through the composite clamp ad_min(ad_max(z, -1), 1); and the
# value on doubles over 1e6 random pairs.
#   Rscript dev/smallsilent-helper-proto2.R
.libPaths(c("C:/Users/adf44/source/r/rellib-r23",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressPackageStartupMessages(library(RTMB))
old_pos <- function(u) 0.5 * (u + abs(u))
old_min <- function(x, m) x - old_pos(x - m)
old_max <- function(x, m) x + old_pos(m - x)
blend_min <- function(x, m) {
  d <- x - m
  a <- abs(d)
  p <- 0.5 * (d + a)
  i <- p / (a + 1e-300)
  (x - p) * (1 - i) + m * i
}
blend_max <- function(x, m) {
  d <- m - x
  a <- abs(d)
  p <- 0.5 * (d + a)
  i <- p / (a + 1e-300)
  (x + p) * (1 - i) + m * i
}
new_min <- function(x, m) {
  d <- x - m
  b <- d - x
  r <- (x - (d - b)) - (m + b)
  a <- abs(d)
  p <- 0.5 * (d + a)
  (x - p) - r * (p / (a + 1e-100))
}
new_max <- function(x, m) {
  d <- m - x
  b <- d - m
  r <- (m - (d - b)) - (x + b)
  a <- abs(d)
  p <- 0.5 * (d + a)
  (x + p) + r * (p / (a + 1e-100))
}
ev <- function(f, x, m) {
  tp <- RTMB::MakeTape(function(p) f(p[1], p[2]), c(x, m))
  p <- c(x, m)
  list(v = tp(p), g = as.vector(tp$jacobian(p)),
       h = as.vector(tp$jacfun()$jacobian(p)), dbl = f(x, m))
}
vals <- c(0, 1e-310, 1e-300, 1e-290, 1e-200, 1e-90, 1e-20, 6.5e-6, 0.1,
          0.69, 1, 1 + 2^-52, 3, 700, 1e15, 2^53, 1e16, 1e17, 9e18, 1e19,
          1e40, 1e300)
vals <- sort(unique(c(vals, -vals)))
ms <- c(-700, -1, -1 + 1e-15, 0, 1e-300, 0.69, 1, 12, 150, 600)
for (arm in c("blend", "twosum")) {
  n <- 0
  same_old_exact <- 0
  old_exact <- 0
  new_exact <- 0
  grad_same <- 0
  hess_zero <- 0
  bad <- character()
  for (nm in c("min", "max")) {
    fo <- if (nm == "min") old_min else old_max
    fn <- if (arm == "blend") {
      if (nm == "min") blend_min else blend_max
    } else if (nm == "min") new_min else new_max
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
      if (oe && identical(o$v, w$v) && identical(o$g, w$g) &&
          identical(o$h, w$h)) same_old_exact <- same_old_exact + 1
      if (identical(o$g, w$g)) grad_same <- grad_same + 1 else
        bad <- c(bad, sprintf("%s x %g m %g grad old %s new %s", nm, x, m,
                              paste(o$g, collapse = " "),
                              paste(w$g, collapse = " ")))
      if (all(w$h == 0)) hess_zero <- hess_zero + 1 else
        bad <- c(bad, sprintf("%s x %g m %g hess %s", nm, x, m,
                              paste(signif(w$h, 3), collapse = " ")))
      if (!ne) bad <- c(bad, sprintf("%s x %g m %g value %.17g want %.17g",
                                     nm, x, m, w$v, tr))
    }
  }
  cat(sprintf(paste("ARM %s POINTS %d old_exact %d new_exact %d",
                    "same_where_old_exact %d grad_same_as_old %d",
                    "hess_zero %d\n"), arm, n, old_exact, new_exact,
              same_old_exact, grad_same, hess_zero))
  cat(head(bad, 30), sep = "\n")
  # the clamp of log1p_ratio() at a tie, on the tape
  for (z in c(-1, 1, 1 + 2^-52, 1 - 2^-53, 0.5, 9e18)) {
    fmn <- if (arm == "blend") blend_min else new_min
    fmx <- if (arm == "blend") blend_max else new_max
    tp <- RTMB::MakeTape(function(p) fmn(fmx(p[1], -1), 1) * p[1], z)
    tq <- RTMB::MakeTape(function(p) old_min(old_max(p[1], -1), 1) * p[1], z)
    cat(sprintf("%s clamp z %.17g v %.17g g %.17g h %.6g | old %.17g %.17g %.6g\n",
                arm, z, tp(z), tp$jacobian(z), tp$jacfun()$jacobian(z),
                tq(z), tq$jacobian(z), tq$jacfun()$jacobian(z)))
  }
}
# doubles, 1e6 random pairs over 600 binades and both signs
set.seed(1)
k <- 1e6
rx <- sample(c(-1, 1), k, TRUE) * 2^runif(k, -1000, 1000) *
  runif(k, 1, 2)
rm <- ifelse(runif(k) < 0.2, rx * (1 + sample(-4:4, k, TRUE) * 2^-52),
             sample(c(-1, 1), k, TRUE) * 2^runif(k, -1000, 1000))
cat(sprintf("RANDOM %d: min exact old %d new %d; max exact old %d new %d\n",
            k, sum(old_min(rx, rm) == pmin(rx, rm)),
            sum(new_min(rx, rm) == pmin(rx, rm)),
            sum(old_max(rx, rm) == pmax(rx, rm)),
            sum(new_max(rx, rm) == pmax(rx, rm))))
bad <- which(new_min(rx, rm) != pmin(rx, rm))
if (length(bad)) print(head(cbind(x = rx[bad], m = rm[bad],
                                  v = new_min(rx, rm)[bad]), 10), digits = 17)
cat("\ndone\n")
