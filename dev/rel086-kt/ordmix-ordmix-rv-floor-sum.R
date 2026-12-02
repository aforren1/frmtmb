# Review of lane ordmix: compare dev/reviews/ordmix-rv-floor.R's output
# across arms with identical().   Rscript dev/reviews/ordmix-rv-floor-sum.R
o <- "dev/rel086-log/kt/ordmix-out/rv"
b <- readRDS(file.path(o, "floor-base.rds"))
l <- readRDS(file.path(o, "floor-lane.rds"))
n <- 0
nev <- 0
for (k in names(b)) {
  x <- b[[k]]
  y <- l[[k]]
  if (!is.null(x$err) || !is.null(y$err)) {
    cat(k, "ERROR", x$err, "|", y$err, "\n")
    next
  }
  fit_same <- identical(x$par, y$par) && identical(x$ll, y$ll)
  ev_same <- identical(x$ev, y$ev)
  nev <- nev + length(x$ev)
  if (fit_same && ev_same) {
    n <- n + 1
  } else {
    cat(k, "fit identical", fit_same, "| fn/gr/he identical", ev_same,
        "| max|dpar|", format(max(abs(x$par - y$par)), digits = 3), "\n")
  }
}
cat("identical fit and fn/gr/he at 10 points:", n, "of", length(b),
    "models (", nev, "evaluation points )\n")
cat("ORDMIX-RV floor-sum done\n")
