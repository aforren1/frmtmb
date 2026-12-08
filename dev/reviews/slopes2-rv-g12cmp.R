# Compare dev/reviews/slopes2-rv-g12.R outputs of the two arms.
b <- readRDS("dev/reviews/slopes2-rv-out/g12-base.rds")
l <- readRDS("dev/reviews/slopes2-rv-out/g12-lib.rds")
rel <- function(x, y) max(abs(x / y - 1), na.rm = TRUE)
for (k in names(b)) {
  x <- b[[k]]
  y <- l[[k]]
  sdx <- unlist(lapply(x$vc, function(e) e$sd))
  sdy <- unlist(lapply(y$vc, function(e) e$sd))
  cat(sprintf("%-12s as %s/%s dll %.2e | fixef est %.2e se %.2e | vc %.2e | fitted SE %.2e | warn %d/%d msg %d/%d conv %d/%d\n",
              k, x$as, y$as, y$ll - x$ll,
              rel(y$fe[, "Estimate"], x$fe[, "Estimate"]),
              rel(y$fe[, "Est.Error"], x$fe[, "Est.Error"]),
              rel(sdy, sdx), rel(y$fs, x$fs),
              length(x$w), length(y$w), length(x$m), length(y$m),
              x$conv, y$conv))
}
