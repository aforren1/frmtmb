# Reviewer (dcert phase 1b review): raw-coordinate probes at the fit's
# point of a silent case (draw 0): for each outer coordinate j, the
# absolute curvature H_jj, and f(p + t e_j) - f(p) for raw steps
# t = +-0.5, 1, 2, 4, 8 (state reset before each); the best such point is
# polished (fc_polish) and compared with the reference value.
#   Rscript dev/dcert-rev-1b-coord.R <case-id>
a <- commandArgs(TRUE); id <- a[1]
setwd("C:/Users/adf44/source/r/frmtmb-wt-dcorpus")
source("dev/fitcorpus/lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
ns <- asNamespace("frmtmb")
cs <- fc_load_cases(id)[[1]]
for (pk in cs$packages) suppressPackageStartupMessages(library(pk, character.only = TRUE))
fit <- fc_capture(cs$fit(fc_draw_data(cs, 0L)))$value
obj <- fit$obj; fn <- fc_safe_fn(obj)
p <- as.numeric(fit$opt$par); np <- length(p); keys <- fc_outer_keys(fit)
saved <- ns$obj_state_save(obj); reset <- function() ns$obj_state_restore(obj, saved)
bx <- fc_bounds(fit, np)
f0 <- fn(p)
H <- fc_hess_ad(obj, p); reset()
ts <- c(-8, -4, -2, -1, -0.5, 0.5, 1, 2, 4, 8)
best <- list(d = 0)
cat(sprintf("%-28s %10s  %s\n", "key", "H_jj", paste(sprintf("%8g", ts), collapse = " ")))
for (j in seq_len(np)) {
  dv <- vapply(ts, function(t) {
    q <- p; q[j] <- q[j] + t
    if (q[j] < bx$lower[j] || q[j] > bx$upper[j]) return(NA_real_)
    reset(); fn(q) - f0 }, 0)
  cat(sprintf("%-28s %10.3g  %s\n", keys[j], H[j, j], paste(sprintf("%8.3g", dv), collapse = " ")))
  i <- which.min(dv)
  if (length(i) && dv[i] < best$d) { q <- p; q[j] <- q[j] + ts[i]; best <- list(d = dv[i], q = q, j = keys[j], t = ts[i]) }
}
ref <- fc_read_tsv(sprintf("dev/fitcorpus/data/refs/%s.tsv", id)); ref <- ref[ref$outer, ]
pr <- ref$p_ref[match(keys, ref$key)]
reset(); fr <- if (all(!is.na(pr))) fn(pr) else NA
cat("f(p) =", format(f0, digits = 10), " f(p_ref) =", format(fr, digits = 10), "\n")
if (best$d < -1e-6) {
  cat("best coordinate move:", best$j, best$t, "change", format(best$d, digits = 5), "\n")
  reset()
  o <- fc_polish(obj, best$q, lower = bx$lower, upper = bx$upper)
  cat("polished from it:", format(o$value, digits = 10), " minus f(p_ref):", format(o$value - fr, digits = 4), "\n")
} else cat("no coordinate move of up to 8 lowers f\n")
cat("done\n")
