# Reviewer follow-up (dcert phase 1b review): d-gp-hbypois draw 0. The
# random-direction probe of dcert-rev-1b-locmax.R found points at scaled
# radius 0.01 lower by 1.43, none at 0.001 or 0.5. Is that a ridge of the
# objective, or the inner (Laplace) mode depending on evaluation history?
# Evaluates f at p, at the best probe point q, and at p again after q, with
# the inner mode reset or carried; then polishes from q.
corpus <- "C:/Users/adf44/source/r/frmtmb-wt-dcorpus"
setwd(corpus)
source("dev/fitcorpus/lib.R")
fc_setup("C:/Users/adf44/source/r/rellib-r29")
cat("frmtmb", format(packageVersion("frmtmb")), find.package("frmtmb"), "\n")
ns <- asNamespace("frmtmb")
id <- "d-gp-hbypois"
cs <- fc_load_cases(id)[[1]]
d <- fc_draw_data(cs, 0L)
fit <- fc_capture(cs$fit(d))$value
obj <- fit$obj
fn <- fc_safe_fn(obj)
p <- as.numeric(fit$opt$par)
np <- length(p)
keys <- fc_outer_keys(fit)
saved <- ns$obj_state_save(obj)
reset <- function() ns$obj_state_restore(obj, saved)
f0 <- fn(p)
H <- fc_hess_ad(obj, p); reset()
D <- sqrt(abs(diag(H)))
set.seed(7)
best <- NULL; bd <- Inf; nlow <- 0
for (r in c(1e-3, 1e-2)) for (i in 1:400) {
  v <- rnorm(np); v <- v / sqrt(sum(v^2))
  q <- p + r * v / D
  if (r == 1e-2) {
    # carried state: evaluate as the probe did (no reset between points)
    dv <- fn(q) - f0
    if (dv < -1e-9) nlow <- nlow + 1
    if (dv < bd) { bd <- dv; best <- q }
  } else fn(q)
}
cat("carried state, radius 1e-2:", nlow, "of 400 lower; best change", format(bd, digits = 6), "\n")
cat("raw step of the best point (q - p):\n"); print(setNames(signif(best - p, 3), keys))
cat("D (sqrt diag H):\n"); print(setNames(signif(D, 3), keys))
# f(q) and f(p) with the state reset before each, and in both orders
reset(); fq_reset <- fn(best)
reset(); fp_reset <- fn(p)
fq_then <- fn(best); fp_after_q <- fn(p)
reset()
cat(sprintf("f(p) fresh %.10g | f(q) fresh %.10g | f(q) after f(p) %.10g | f(p) after f(q) %.10g\n",
            fp_reset, fq_reset, fq_then, fp_after_q))
# the same probe with the state reset before every point
set.seed(7)
for (i in 1:400) { v <- rnorm(np); v <- v / sqrt(sum(v^2)); NULL }
set.seed(7); nlow2 <- 0; bd2 <- Inf
for (r in c(1e-3, 1e-2)) for (i in 1:400) {
  v <- rnorm(np); v <- v / sqrt(sum(v^2))
  if (r == 1e-2) { reset(); dv <- fn(p + r * v / D) - f0
    if (dv < -1e-9) nlow2 <- nlow2 + 1; bd2 <- min(bd2, dv) }
}
cat("state reset before each point, radius 1e-2:", nlow2, "of 400 lower; min change", format(bd2, digits = 6), "\n")
# the inner mode at p: carried from q vs fresh
reset(); fn(p); b_fresh <- obj$env$last.par.best
fn(best); fn(p); b_carried <- obj$env$last.par
reset()
r <- obj$env$random
cat("inner mode at p, fresh vs carried from q: max |diff| =",
    format(max(abs(b_fresh[r] - b_carried[r])), digits = 3), "\n")
# polish from q
o <- fc_polish(obj, best, lower = fc_bounds(fit, np)$lower, upper = fc_bounds(fit, np)$upper)
cat("polish from q: value", format(o$value, digits = 10), "\n")
ref <- fc_read_tsv(sprintf("dev/fitcorpus/data/refs/%s.tsv", id)); ref <- ref[ref$outer, ]
pr <- ref$p_ref[match(keys, ref$key)]
reset(); cat("f(p_ref) fresh", format(fn(pr), digits = 10), "\n")
cat("done\n")
