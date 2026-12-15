# Lane certlow item 3: quad_settle()'s Newton bound against the fit end's.
# A gaussian fit's tape, moved from its maximum along its weakest direction
# so that a Newton step would gain `gain`; quad_settle() is run there with
# an optimizer that stops at once on a failure code ("stuck"), and the fit
# end's test (newton_room() + its flat allowance at min(conv_at_max_tol,
# grad_tol)) is read on the same point. One quantity, so the two answers
# must agree at every gain.
# Usage: Rscript dev/certlow-p3.R <before|after>
source("dev/certlow-head.R")
set.seed(1)
d <- data.frame(x = stats::rnorm(100))
d$y <- 1 + 0.5 * d$x + stats::rnorm(100)
fit <- frm(y ~ x, data = d)
obj <- fit$obj
p0 <- fit$opt$par
H <- obj$he(p0)
e <- eigen(H, symmetric = TRUE)
v <- e$vectors[, ncol(H)]
lam <- e$values[ncol(H)]
stuck <- function(par, fn, gr, lower, upper, control) {
  list(par = par, objective = fn(par), convergence = 1L,
       message = "false convergence (8)")
}
ctl <- fit$control
ctl$optimizer <- stuck
tol_end <- min(ns$conv_at_max_tol, ctl$grad_tol)
for (gain in c(5e-6, 9e-6, 1.2e-5, 1.5e-5, 1.9e-5, 2.5e-5, 4e-5)) {
  t <- sqrt(2 * gain / lam)
  p <- p0 + t * v
  g <- as.numeric(obj$gr(p))
  room <- ns$newton_room(obj$he(p), g, tol_end)
  at_max <- isTRUE(room + (attr(room, "flat_bound") %||% 0) <= tol_end)
  r <- ns$quad_settle(obj, list(par = p, objective = obj$fn(p),
                                convergence = 1L, message = "x"),
                      tape_at = function(q) obj, control = ctl,
                      bounds = list(), par_units = NULL, warn = FALSE)
  cat(sprintf("gain %-8g quad_settle: settled %-5s newton %.4g | fit end at max: %s (bound %g)%s\n",
              gain, r$info$settled, r$info$newton, at_max, tol_end,
              if (!identical(isTRUE(r$info$settled), at_max)) "  DISAGREE" else ""))
}
cat("P3 DONE\n")
