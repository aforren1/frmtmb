# Reviewer (dcert phase 1b review): is the fit's point of a silent case a
# local maximum of the objective, checked by values, not by the AD Hessian?
#   Rscript dev/dcert-rev-1b-locmax.R <case-id> [draw]
# Run from the frmtmb-wt-dcert root; reads the corpus read-only.
# For draw k: fit; at p = fit$opt$par on the fit's tape:
#  (1) fc_hess_ad() scaled to unit diagonal: eigenvalues;
#  (2) for the 3 smallest eigenvectors v (scaled coords), value-based
#      curvature (f(p+hv)+f(p-hv)-2f(p))/h^2 at h = 1e-1, 1e-2, 1e-3, and
#      the lowest f(p +- t v) - f(p) for t in 0.01..1;
#  (3) 400 random unit directions (scaled coords) at radii 1e-3, 1e-2,
#      1e-1, 0.5: how many have f below f(p) - 1e-9;
#  (4) the segment p -> p_ref (the corpus reference point, user tape):
#      f(p + s (p_ref - p)) - f(p) at s in (0, 1].
a <- commandArgs(TRUE)
id <- a[1]
k <- if (length(a) > 1) as.integer(a[2]) else 0L
corpus <- "C:/Users/adf44/source/r/frmtmb-wt-dcorpus"
here <- getwd()
setwd(corpus)
source("dev/fitcorpus/lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
cs <- fc_load_cases(id)[[1]]
for (p in cs$packages) suppressPackageStartupMessages(library(p, character.only = TRUE))
d <- fc_draw_data(cs, k)
cap <- fc_capture(cs$fit(d))
fit <- cap$value
cat("case", id, "draw", k, "warnings:", paste(cap$wcls, collapse = ","),
    "messages:", paste(cap$mcls, collapse = ","), "\n")
obj <- fit$obj
fn <- fc_safe_fn(obj)
p <- as.numeric(fit$opt$par)
np <- length(p)
keys <- fc_outer_keys(fit)
f0 <- fn(p)
cat("np", np, " f(p) =", format(f0, digits = 15), "\n")
ref <- fc_read_tsv(sprintf("dev/fitcorpus/data/refs/%s.tsv", id))
ref <- ref[ref$outer, ]
pr <- ref$p_ref[match(keys, ref$key)]
cat("reference keys matched:", sum(!is.na(pr)), "of", np, "\n")
if (all(!is.na(pr))) cat("f(p_ref) on this draw's tape =", format(fn(pr), digits = 15),
                         " gap f(p) - f(p_ref) =", format(f0 - fn(pr), digits = 6), "\n")
g <- as.numeric(obj$gr(p))
H <- fc_hess_ad(obj, p)
D <- sqrt(abs(diag(H)))
cat("diag(H) <= 0:", sum(diag(H) <= 0), "\n")
S <- H / outer(D, D)
e <- eigen(S, symmetric = TRUE)
ev <- e$values / max(abs(e$values))
cat("scaled eigenvalues (relative):", format(signif(sort(ev), 3)), "\n")
cat("scaled gradient max |g/D|:", format(max(abs(g / D)), digits = 3), "\n")
step <- function(v, t) p + t * v / D
o <- order(e$values)
for (j in o[seq_len(min(3, np))]) {
  v <- e$vectors[, j]
  cv <- vapply(c(1e-1, 1e-2, 1e-3), function(h)
    (fn(step(v, h)) + fn(step(v, -h)) - 2 * f0) / h^2, 0)
  ts <- c(0.01, 0.03, 0.1, 0.3, 1)
  dl <- vapply(ts, function(t) min(fn(step(v, t)), fn(step(v, -t))) - f0, 0)
  top <- order(-abs(v))[1:min(3, np)]
  cat(sprintf("eigvec rel eig %.3g (loads %s): value curvature h=1e-1,1e-2,1e-3: %s\n   min f(p +- t v) - f(p), t=%s: %s\n",
              ev[j], paste(sprintf("%s %.2f", keys[top], v[top]), collapse = ", "),
              paste(format(signif(cv, 3)), collapse = " "),
              paste(ts, collapse = ","), paste(format(signif(dl, 3)), collapse = " ")))
}
set.seed(7)
for (r in c(1e-3, 1e-2, 1e-1, 0.5)) {
  low <- 0; mind <- Inf
  for (i in 1:400) {
    v <- rnorm(np); v <- v / sqrt(sum(v^2))
    dv <- fn(step(v, r)) - f0
    mind <- min(mind, dv)
    if (dv < -1e-9) low <- low + 1
  }
  cat(sprintf("radius %-6g: %3d of 400 random directions lower by > 1e-9; min change %.3g\n", r, low, mind))
}
if (all(!is.na(pr))) {
  ss <- c(1e-4, 1e-3, 0.01, 0.03, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1)
  dv <- vapply(ss, function(s) fn(p + s * (pr - p)) - f0, 0)
  cat("segment p -> p_ref, f - f(p) at s =", paste(ss, collapse = ","), ":\n  ",
      paste(format(signif(dv, 3)), collapse = " "), "\n")
  cat("max barrier on the segment:", format(max(dv), digits = 4), "\n")
}
cat("done\n")
