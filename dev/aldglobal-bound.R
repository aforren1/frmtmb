# Lane aldglobal, item 5695: asym_laplace() with a binding bound on the
# quantile or sigma (the release review's data, seed 8411,
# dev/reviews/rel084-review-alapse2.R). Is the fit at the constrained
# maximum, and what does it warn?
#   Rscript dev/aldglobal-bound.R <base|lane>
lib_arg <- commandArgs(TRUE)[1]
source("dev/aldglobal-common.R")
set.seed(8411)
n <- 120
d <- data.frame(x = rnorm(n))
d$y <- 0.5 + 0.8 * d$x + rexp(n) - 1 + 0.3 * rnorm(n)
al <- asym_laplace()
q0 <- -1.8558
s0 <- -2.1059
show <- function(lab, r) {
  f <- r$v
  if (inherits(f, "error")) {
    cat(lab, "ERROR", conditionMessage(f), "\n")
    return(invisible(NULL))
  }
  dp <- ns$eval_dpars(f)[[1]]
  cat(sprintf("%s: ll %.10f code %d q %.6f log sigma %.6f global %s [%s]\n",
              lab, as.numeric(logLik(f)), f$opt$convergence,
              dp$quantile[1], log(dp$sigma[1]),
              isTRUE(f$opt$ald_cert$global),
              paste(unique(sub("^frmtmb_", "", r$wc)), collapse = ",")))
  for (i in seq_along(r$w)) {
    if (!r$wc[i] %in% "frmtmb_ald_no_se") {
      cat("   ", r$wc[i], ":", substr(r$w[i], 1, 300), "\n")
    }
  }
  invisible(f)
}
# a binding bound on the quantile's intercept
rb <- cap(frm(bf(y ~ x, quantile ~ 1), family = al, data = d,
              prior = set_prior("", class = "Intercept", dpar = "quantile",
                                lb = q0 - 3, ub = q0 - 0.5)))
fb <- show("quantile box [q0-3, q0-0.5]", rb)
pb <- ns$eval_dpars(fb)[[1]]$quantile[1]
rf <- cap(frm(bf(y ~ x, quantile = pb), family = al, data = d))
show(sprintf("fixed quantile at the bound, %.6f", pb), rf)
# the quantile process restricted to the box: the profile's maximum
pr <- suppressWarnings(quantreg::rq(y ~ x, tau = -1, data = d))
taus <- pr$sol[1, ]
B <- pr$sol[-(1:3), , drop = FALSE]
X <- cbind(1, d$x)
lo_b <- plogis(q0 - 3)
hi_b <- plogis(q0 - 0.5)
top <- -Inf
for (j in seq_len(ncol(B))) {
  lo <- max(taus[j], lo_b)
  hi <- min(if (j < ncol(B)) taus[j + 1] else 1, hi_b)
  if (hi <= lo) next
  rr <- d$y - drop(X %*% B[, j])
  prof <- function(p) n * (log(p) + log1p(-p) -
                             log(sum(rr * (p - (rr < 0))) / n) - 1)
  top <- max(top, optimize(prof, c(lo, hi), maximum = TRUE,
                           tol = 1e-12)$objective)
}
cat(sprintf("quantile process inside the box: highest %.10f\n", top))
# an unbound quantile: where is the maximum?
show("quantile free", cap(frm(bf(y ~ x, quantile ~ 1), family = al,
                              data = d)))
# a binding bound on sigma, the quantile estimated
rs <- cap(frm(bf(y ~ x, quantile ~ 1, sigma ~ 1), family = al, data = d,
              prior = set_prior("", class = "Intercept", dpar = "sigma",
                                lb = s0 + 0.3, ub = 3)))
show("sigma box [s0+0.3, 3], quantile estimated", rs)
# a binding bound on sigma, the quantile fixed: the concave case
rs2 <- cap(frm(bf(y ~ x, quantile = 0.2, sigma ~ 1), family = al, data = d,
               prior = set_prior("", class = "Intercept", dpar = "sigma",
                                 lb = s0 + 0.6, ub = 3)))
show("sigma box [s0+0.6, 3], quantile 0.2", rs2)
cat("DONE\n")
