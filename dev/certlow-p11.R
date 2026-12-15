# Lane certlow item 11: frm_bootstrap()'s converged flag on fits whose
# optimizer reports a non-zero code at the maximum (nlminb run to its
# end, reported as code 1) and on fits stopped where they start. 20 ulp
# draws of y, nsim 4 each.
# Usage: Rscript dev/certlow-p11.R <before|after>
source("dev/certlow-head.R")
code9 <- function(par, fn, gr, lower, upper, control) {
  o <- stats::nlminb(par, fn, gr, lower = lower, upper = upper,
                     control = list(iter.max = 1000, eval.max = 2000))
  list(par = o$par, objective = o$objective, convergence = 1L,
       message = "function evaluation limit reached without convergence (9)")
}
stuck <- function(par, fn, gr, lower, upper, control) {
  list(par = par, objective = fn(par), convergence = 1L,
       message = "false convergence (8)")
}
set.seed(5)
d0 <- data.frame(x = stats::rnorm(40))
d0$y <- stats::rnorm(40, 1 + 0.5 * d0$x)
n9 <- ns9 <- nst <- 0L; lvl <- character(0)
for (k in 0:19) {
  d <- d0
  d$y <- d0$y * (1 + 2e-15 * k)
  fit <- frm(y ~ x, data = d,
             control = frmtmb_control(optimizer = code9, restarts = 0))
  lvl <- c(lvl, fit$cert$level)
  bs <- frm_bootstrap(fit, nsim = 4, seed = 1)
  n9 <- n9 + sum(bs$converged)
  fit$control$optimizer <- stuck
  bs <- frm_bootstrap(fit, nsim = 4, seed = 1)
  nst <- nst + sum(bs$converged)
}
cat("original fits (code 1 at the maximum):", paste(names(table(lvl)), table(lvl), sep = "=", collapse = " "), "\n")
cat("code 1 at the maximum: converged", n9, "of", 20 * 4, "replicates\n")
cat("stopped at the start:  converged", nst, "of", 20 * 4, "replicates\n")
cat("P11 DONE\n")
