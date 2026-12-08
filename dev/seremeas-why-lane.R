# Copy of dev/reviews/cumse-rr-why.R (c5198119) for lane seremeas, on rellib-r27 unless wt-seremeas-lib is first.
# Re-review of lane cumse, fix round 2: why se_axis_remeasure() leaves a
# row it asked. Replays its steps on the fit's own Hessian for each asked
# row: se_obj_curv() (value, step, full/half ratio by hand), the gradient
# differences at the step and the half step, and each agreement test.
#   Rscript cumse-rr-why.R <K: 2|3> <group: 0|1> <seed> <k>
a <- commandArgs(trailingOnly = TRUE)
K <- as.integer(a[1]); grp <- a[2] == "1"
seed <- as.integer(a[3]); k <- as.integer(a[4])
deg <- 7L
.libPaths(c("C:/Users/adf44/source/r/wt-seremeas-lib",
            "C:/Users/adf44/source/r/rellib-r27",
            "C:/Users/adf44/AppData/Local/R/win-library/4.6"))
suppressMessages(library(frmtmb))
cat("lib:", dirname(find.package("frmtmb")), "K", K, "group", grp, "seed",
    seed, "k", k, "\n")
set.seed(seed)
n <- 300L
ng <- 30L
d <- data.frame(x = stats::runif(n, 1, 2),
                g = factor(rep(seq_len(ng), length.out = n)))
u <- stats::rnorm(ng, 0, 0.5)[d$g]
cuts <- if (K == 2) c(-Inf, 0.4, Inf) else c(-Inf, 0, 0.8, Inf)
d$yc <- factor(cut(0.8 * (sin(3 * d$x) + u) + stats::rlogis(n), cuts,
                   labels = c("lo", "mid", "hi")[seq_len(K)]), ordered = TRUE)
d$x <- d$x * (1 + 2e-15 * k)
for (j in 1:deg) d[[paste0("x", j)]] <- d$x^j
xs <- paste0("x", 1:deg)
fo <- stats::as.formula(paste("yc ~", paste(xs, collapse = " + "),
                              if (grp) "+ (1 | g)"))
fit <- suppressWarnings(suppressMessages(
  frm(fo, data = d, family = cumulative(), REML = TRUE)))
h <- fit$cache$hessian_fixed
H <- h$H; E <- h$E
p <- fit$opt$par
cat("par:", format(p, digits = 6), "\nunits:", format(fit$par_units),
    "\ngrad_tol:", format(fit$control$grad_tol %||% 1e-3), "\n")
print(H); print(E)
dg <- diag(H); ne <- apply(abs(E), 1, max); big <- max(abs(dg))
cat("diag/noise:", format(abs(dg) / ne, digits = 4), " noise/big:",
    format(ne / big, digits = 4), "\n")
obj <- fit$obj
sv <- frmtmb:::obj_state_save(obj)
f <- function(x) obj$fn(x)
gr <- function(x) as.numeric(obj$gr(x))
f0 <- f(p)
for (i in seq_along(p)) {
  if (!(abs(dg[i]) <= 1000 * ne[i] || ne[i] == 0)) next
  e <- numeric(length(p)); e[i] <- 1
  s <- 1
  for (it in 0:20) {
    full <- f(p + s * e) + f(p - s * e) - 2 * f0
    half <- f(p + s * e / 2) + f(p - s * e / 2) - 2 * f0
    cat(sprintf("  row %d step %g: full %.6g half %.6g ratio %.4g\n", i, s,
                full, half, full / half))
    if (!is.finite(full) || full >= 4 * (fit$control$grad_tol %||% 1e-3)) break
    s <- 4 * s
  }
  c0 <- frmtmb:::se_obj_curv(fit, p, e)
  st <- attr(c0, "step")
  cat(sprintf("  row %d: se_obj_curv %s step %s\n", i, format(c0),
              format(st)))
  if (is.null(st)) next
  w <- (gr(p + st * e) - gr(p - st * e)) / (2 * st)
  w2 <- (gr(p + st / 2 * e) - gr(p - st / 2 * e)) / st
  cat("  w :", format(w, digits = 6), "\n  w2:", format(w2, digits = 6), "\n")
  cat(sprintf(paste("  tests: w_i/c0-1 %.3g | w2_i/w_i-1 %.3g |",
                    "max|w-w2|/max|w| %.3g (limit 0.01 each)\n"),
              w[i] / as.numeric(c0) - 1, w2[i] / w[i] - 1,
              max(abs(w - w2)) / max(abs(w))))
}
frmtmb:::obj_state_restore(obj, sv)
